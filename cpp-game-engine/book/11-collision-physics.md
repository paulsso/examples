# Chapter 11 — Collision and Physics

A game world is a stage on which objects move and touch. The player lands on
a platform and does not fall through it; a bullet stops at a wall; a crate
flies away from an explosion. Two pieces of the engine produce all of this.
*Collision detection* answers a geometric question: do these two shapes
overlap, and if so, by how much and in which direction? *Physics
integration* answers a numerical question: given where an object is, how
fast it moves and what forces act on it, where will it be one time step
later? Both are easy to answer in a way that works in a demo and fails in
a shipped game, when a fast object passes through a thin wall, a resting
crate jitters forever, or a stiff spring explodes. This chapter teaches the
course's simple tests and then derives the mathematics that tells you when
they stop working.

The first half follows the course's own code in `main.cpp`: `AABB` with
`aabb_overlap` and `aabb_penetration`, `CircleShape` with `circle_overlap`
and `circle_vs_aabb`, and `Body` with `integrate`, all exercised by
`demo_collision_and_physics`. The second half looks under the hood. It
treats every integrator as a 2×2 matrix and reads stability and energy
behaviour off it, proving that the course's choice to update velocity
before position makes the method *symplectic*. It generalizes the box test
to any convex shape with the separating axis theorem, the Minkowski
difference and the GJK algorithm, and ends with the two classic failures
of a discrete simulation: tunnelling and stiffness.

After this chapter you can write overlap and penetration routines for
boxes, circles and convex polygons; resolve contacts so that characters
slide; predict from one number, `hω`, whether a time step is stable; explain
why a game prefers a bounded energy error to a growing one; and design a
shape interface around a single *support function*. The chapter builds on
the `Vec2` of [Chapter 3](03-game-math.md#311-the-vec2-struct), the
virtual interfaces of [Chapter 5](05-polymorphism.md#512-abstract-classes-and-interfaces)
and the fixed time step of [Chapter 9](09-game-loop.md#92-the-fixed-timestep).
All examples come from `book/examples/ch11.cpp`, which includes the course's `main.cpp`, checks every number quoted here and
runs under AddressSanitizer and UndefinedBehaviorSanitizer on x86-64 Linux
with GCC 13.3, libstdc++ and the Itanium C++ ABI. The course's `Vec2` holds
two `float`s; the analysis code uses `double`.

## 11.1 Shapes and Overlap Tests

A collision test maps two shapes to a yes-or-no answer, often with a small
correction vector. This sub chapter studies the two shapes a 2D game needs
most, boxes and circles.

### 11.1.1 Axis-Aligned Bounding Boxes

An *axis-aligned bounding box* (AABB) is a rectangle with sides parallel to
the coordinate axes: the simplest useful shape, and the one engines wrap
around every other shape for a quick first test.

#### Boxes as Two Corners

The course stores a box as its two extreme corners:

```cpp
struct AABB {
    Vec2 min;
    Vec2 max;
};

static bool aabb_overlap(const AABB& a, const AABB& b)
{
    return a.min.x < b.max.x && a.max.x > b.min.x &&
           a.min.y < b.max.y && a.max.y > b.min.y;
}
```

Read the test one axis at a time. On the x axis, box `a` covers the
interval `[a.min.x, a.max.x]` and box `b` covers `[b.min.x, b.max.x]`.
Two intervals overlap unless one lies wholly to the left of the other, so
the x condition is "a starts before b ends, and a ends after b starts".
The boxes overlap exactly when their x intervals overlap *and* their y
intervals overlap. Think of two sheets of paper on a desk, squared up to
the desk's edges: you can always see whether they overlap by looking along
the table from the front and from the side. If either view shows a gap,
the sheets are apart. That "look from two directions" idea is the
separating axis theorem of [§11.3.1](11-collision-physics.md#1131-the-separating-axis-theorem)
in its simplest form.

Because `&&` short-circuits (C++20 [expr.log.and]), far-apart pairs cost
one or two comparisons. The comparisons are strict, so boxes that share an
edge do *not* overlap: after the push of the next topic a resolved box sits
exactly on the obstacle's edge, and the strict test reports it clear.

`AABB` is an *aggregate*, a class with no user-declared or inherited
constructors, no private or protected direct non-static data members, no
virtual functions and no virtual, private or protected base classes
(C++20 [dcl.init.aggr]), so it is
initialized member by member with braces: `AABB player{ {0, 0}, {2, 2} }`.
C++20 adds *designated initializers*, which name the members as in C (the
C book, §6.1.1), but only in declaration order:
`AABB{ .min = {0, 0}, .max = {2, 4} }`. `AABB` is also *trivially copyable* (C++20 [basic.types]): copying it is copying its
16 bytes. Under the x86-64 System V calling convention that GCC follows on
Linux, a `Vec2` of two `float`s travels in one XMM register and an `AABB`
passed by value in two. The course passes `const AABB&`, a pointer; since
these functions are `static` (internal linkage) and tiny, the optimizer
inlines them and the difference disappears.

**Example 11.1** (Boxes as two corners). The program measures the course's
types, checks the two type traits, and tests the player box `[0,2]×[0,2]`
against the wall `[1.5,4]×[0,4]` and against a box that only shares the
edge `x = 2` (written with designated initializers).

```text
--- Example 11.1: Boxes as two corners
sizeof: Vec2 8, AABB 16, CircleShape 12, Body 16
aggregate: yes, trivially copyable: yes
player [0,2]x[0,2] vs wall [1.5,4]x[0,4]: overlap
player vs box sharing the edge x = 2:  apart
```

The overlap region, computed independently as the intersection of the
intervals, is 0.5 wide and 2 tall. `CircleShape` is 12 bytes with no
padding, since every member has 4-byte alignment.

#### Resolving Along the Least-Penetration Axis

Detecting an overlap is half the job; the engine must also separate the
objects. The course's `aabb_penetration` computes the four distances that
would push `a` out of `b` to the right, left, and along the two vertical
directions, and returns the shortest as a vector:

```cpp
static Vec2 aabb_penetration(const AABB& a, const AABB& b)
{
    float push_right = b.max.x - a.min.x;       /* push a to the right  */
    float push_left = a.max.x - b.min.x;        /* push a to the left   */
    float push_down = b.max.y - a.min.y;
    float push_up = a.max.y - b.min.y;

    float min_x = std::min(push_right, push_left);
    float min_y = std::min(push_down, push_up);

    if (min_x < min_y) {
        return { (push_right < push_left) ? push_right : -push_left, 0.0f };
    }
    return { 0.0f, (push_down < push_up) ? push_down : -push_up };
}
```

The smallest push is the *minimum translation vector* (MTV): the shortest
move that ends the overlap. Two details deserve a comment. First, the
vertical names assume screen coordinates with y pointing down:
`push_down` moves `a` toward +y. In the physics convention of the ball
demo below, with y pointing up, the same vector moves `a` up
([§3.2.1](03-game-math.md#321-dot-and-cross-products) compares the two
conventions). The arithmetic is right in both conventions; only the names are
screen-centric. Second, on a tie (`min_x == min_y`) the strict `<` sends
the push along y. A character landing exactly on the corner of a ledge is
therefore placed on top of it, the forgiving choice in a platformer.

The function has a precondition: the boxes overlap. For separated boxes at
least one push distance is negative and the result means nothing, so
callers test `aabb_overlap` first, as `demo_collision_and_physics` does.

**Example 11.2** (The least-penetration push). The player and wall of
Example 11.1, with the four candidate distances:

```text
--- Example 11.2: The least-penetration push
push_right 4.00  push_left 0.50  push_down 4.00  push_up 2.00
aabb_penetration -> (-0.50, 0.00)
after the push: player [-0.50,1.50], overlap no
```

The player overlaps the wall by half a unit horizontally and by two units
vertically, so it is pushed half a unit to the left. Its right edge then
lands exactly on 1.5, the wall's left edge, and the strict test reports no
overlap. Here the arithmetic is exact in `float`; in general, rounding can
leave a residual overlap of one unit in the last place, which is why
engines add a small *slop* or *skin* tolerance to contact tests.

Why the *least* axis? Because it makes characters slide. A character
moving diagonally down and right along a floor sinks slightly into it each
frame; the least push is straight up, which cancels the vertical part of
the motion and keeps the horizontal part. The naive policy "if the move
causes an overlap, undo the move" cancels both, and the character sticks
as if glued.

**Example 11.3** (Sliding versus sticking). A 1×1 box starts 0.2 above a
wide floor and moves by `(+0.5, −0.5)` each frame for six frames, once with
`aabb_penetration` and once with the undo policy.

```text
--- Example 11.3: Sliding versus sticking
6 frames of (+0.5, -0.5) into a floor at y = 0
least-penetration push: x = 3.00, y = 0.00 (6 pushes)
undo-the-move:          x = 0.00, y = 0.20
```

The pushed box travels the full `6 × 0.5 = 3` units along the floor; the
undo policy never moves at all, because every proposed move overlaps.

#### Exercises

**Exercise 11.1.** Predict `aabb_overlap(a, c)` for `a = {{0,0},{2,2}}`
and `c = {{2,2},{3,3}}`, two boxes touching at one corner.

<details><summary>Answer</summary>

False. `a.max.x > c.min.x` is `2 > 2`, which fails. With strict
comparisons, contact along an edge or at a corner is not overlap.

</details>

**Exercise 11.2.** Compute `aabb_penetration(a, b)` for
`a = {{0,0},{2,2}}` and `b = {{1.9,1.9},{4,4}}`.

<details><summary>Answer</summary>

`push_left = 2 − 1.9` and `push_up = 2 − 1.9` are the same `float`
expression, so `min_x == min_y`. The strict `<` fails and the push goes
along y: the result is `(0, −0.1)` (up to `float` rounding of 0.1). The
program checks both components.

</details>

**Exercise 11.3.** A colleague "simplifies" `aabb_penetration` with
`const float& min_x = std::min(b.max.x - a.min.x, a.max.x - b.min.x);`.
What is wrong?

<details><summary>Answer</summary>

`std::min` takes and returns `const T&`. Its arguments here are temporaries,
which are destroyed at the end of the full-expression (C++20
[class.temporary]); the reference `min_x` then dangles, and reading it is
undefined behaviour. Lifetime extension applies only when a temporary is
bound *directly* to the reference, not to a reference returned by a
function. Declare `float min_x` (a copy), as the course does.

</details>

### 11.1.2 Circles and the Closest Point

Circles are the second workhorse shape: explosions, pickups, the round
hit boxes of characters seen from above. A circle is described by a centre
and a radius, and every test on it comes down to a distance.

#### Comparing Squared Distances

Two circles overlap when the distance between their centres is less than
the sum of their radii. The course compares the *squares* of the two sides:

```cpp
struct CircleShape {
    Vec2 center;
    float radius = 0.0f;
};

static bool circle_overlap(const CircleShape& a, const CircleShape& b)
{
    Vec2 d = b.center - a.center;
    float r = a.radius + b.radius;
    return dot(d, d) < r * r;
}
```

Both sides are non-negative, and on non-negative numbers squaring is
monotonic: `|d| < r` holds exactly when `|d|² < r²`. The square root,
the slowest operation in the test, simply drops out. It is like comparing
two areas of square fields instead of the lengths of their sides: whichever
field is larger has the longer side, so you never need to measure the
side. `dot(d, d)` is the squared length of `d` (the dot product of
[§3.2.1](03-game-math.md#321-dot-and-cross-products) of a vector with itself).

**Example 11.4** (Circles by squared distance). The demo's bomb blast of
radius 3 at the origin against a crate of radius 1.5 at `(4, 0)`, and the
same crate moved to exactly touching distance:

```text
--- Example 11.4: Circles by squared distance
bomb r=3 at (0,0), crate r=1.5 at (4,0): |d|^2 = 16.00, (r1+r2)^2 = 20.25 -> hit
crate moved to (4.5,0), exactly touching: miss
```

`16 < 20.25`, so the blast reaches the crate. At distance 4.5 the sides are
equal and the strict `<` reports a miss, the same convention as the boxes.

#### Circle Against Box by Clamping

A circle against a box looks harder: the circle can touch a face or a
corner, and a case analysis over nine regions is the obvious approach.
The course replaces it with one idea. The point of the box closest to the
circle's centre is found by clamping each coordinate of the centre into
the box's range, and the circle touches the box exactly when that closest
point lies inside the circle:

```cpp
static bool circle_vs_aabb(const CircleShape& c, const AABB& box)
{
    Vec2 closest{
        clampf(c.center.x, box.min.x, box.max.x),
        clampf(c.center.y, box.min.y, box.max.y),
    };
    Vec2 d = c.center - closest;
    return dot(d, d) < c.radius * c.radius;
}
```

Why does clamping find the closest point? Squared distance
`(x − cx)² + (y − cy)²` is a sum of one term per axis, and the box allows
each coordinate to vary independently over its interval. Each term is
minimized separately by the point of the interval nearest to the centre's
coordinate, which is the clamp. A centre to the right of the box clamps to
its right face; a centre beyond a corner clamps to the corner; a centre
inside clamps to itself. The nine regions are still there, but the clamp
visits them for you.

`clampf` is the course's `std::max(lo, std::min(v, hi))`
([§3.2.2](03-game-math.md#322-interpolation-clamping-and-angles), which
also covers its behaviour on NaN).
The standard library has `std::clamp` (C++17), but it has a precondition,
`!(hi < lo)` (C++20 [alg.clamp]), and violating a library precondition is
undefined behaviour. `clampf` simply returns `lo` for an inverted range.

**Example 11.5** (Circle against box by clamping). The demo's bomb against
the wall, and a circle of radius 1.2 at `(5, 5)` near the wall's corner
`(4, 4)`.

```text
--- Example 11.5: Circle against box by clamping
bomb: closest point (1.5, 0.0), distance^2 2.25 < 9 -> hit
circle r=1.2 at (5,5): closest (4.0, 4.0), distance 1.414 -> miss
  but its bounding box overlaps the wall: yes
```

The second case shows why the clamp matters. The circle's bounding box
`[3.8, 6.2]²` overlaps the wall, so a box-only test would report a hit;
but the corner is `√2 ≈ 1.414` away from the centre, more than the radius.
Bounding boxes are cheap and *conservative*: they never miss a real
contact, but they report false ones near corners. Engines therefore use
them as a *broad phase*, to discard far-apart pairs quickly, and run an
exact *narrow phase* test such as `circle_vs_aabb` on the survivors.

#### Exercises

**Exercise 11.4.** Write `circle_penetration(a, b)` returning the MTV that
pushes `b` out of `a`, and evaluate it for the bomb and the crate.

<details><summary>Answer</summary>

`Vec2 d = b.center - a.center; float depth = a.radius + b.radius - d.length();`
then return `d.normalized() * depth`. For the bomb and crate, `d = (4, 0)`
and the depth is `4.5 − 4 = 0.5`, so the crate is pushed by `(0.5, 0)`.
This step needs the square root, but only for pairs that already passed
the squared test. Concentric circles have no direction (`normalized`
returns the zero vector), and a real engine picks an arbitrary axis.

</details>

**Exercise 11.5.** A tile-based game stores positions as `int`. What can
go wrong with `dx*dx + dy*dy < r*r` in `int`?

<details><summary>Answer</summary>

Signed overflow, which is undefined behaviour (C++20 [expr.pre]). With a
32-bit `int`, `46341² > INT_MAX` while `46340² ≤ INT_MAX`, so a separation
of about 46,000 units on one axis (or 32,768 on both) already overflows.
The optimizer may assume overflow never happens. Compute in `std::int64_t`.

</details>

**Exercise 11.6.** Predict `circle_vs_aabb` for a circle of radius 0 at
`(1, 1)` and the box `{{0,0},{2,2}}`. Is that what a game wants?

<details><summary>Answer</summary>

False. The clamp returns the centre itself, `d = (0, 0)`, and `0 < 0`
fails. A point strictly inside a box is reported as not touching it. A
point-in-box query should use `aabb`-style interval tests, or the
comparison should be `<=` for this use.

</details>

## 11.2 Integrating Motion

Collision tests ask where objects are; integration decides where they go.
This sub chapter starts from the course's two-line `integrate` and its
bouncing ball, then explains which integrators are stable and which
conserve energy.

### 11.2.1 Euler's Method in Two Orders

Newton's second law gives acceleration; the engine needs positions. The
bridge is a *time integrator*: a rule that advances position and velocity
by one time step `h` (the `dt` of [Chapter 9](09-game-loop.md#921-the-accumulator-loop)'s fixed-step loop).

#### The Body and Its Step

The course's moving object and its step are short:

```cpp
struct Body {
    Vec2 position;
    Vec2 velocity;
};

static void integrate(Body& body, Vec2 gravity, float dt)
{
    body.velocity += gravity * dt;
    body.position += body.velocity * dt;
}
```

The mathematics is the pair of equations `dx/dt = v`, `dv/dt = a`.
Replace each derivative by a difference over one step and you get *Euler's
method*. There are two ways to do it. *Explicit* (forward) Euler uses the
old velocity to move the position, then updates the velocity:
`x += h·v; v += h·a`. *Semi-implicit* (symplectic) Euler updates the
velocity first and moves with the *new* velocity: `v += h·a; x += h·v`.
The course uses the second. The two programs differ only in the order of
two statements, which shows that in C++, as in C, the order of
statements is part of the algorithm: each `+=` is a full-expression whose
side effect is complete before the next statement begins (C++20
[intro.execution]).

Think of a driver who glances at the speedometer once a second: explicit
Euler drives the next second at the speed it read, semi-implicit Euler
first presses the pedal and then drives at the new speed. Both are wrong,
in opposite directions.

**Example 11.6** (One step, two orders). One step of 0.1 s from rest at
height 10 under `g = 9.81`, with the course's `integrate` and an explicit
version written the other way round:

```text
--- Example 11.6: One step, two orders
after one step of 0.1 s from rest at y = 10:
  semi-implicit (course): y = 9.90190, vy = -0.981
  explicit Euler:         y = 10.00000, vy = -0.981
  exact:                  y = 9.95095, vy = -0.981
```

The exact fall is `g h²/2`. Semi-implicit Euler falls twice that;
explicit Euler not at all. They miss by the same `0.04905`, on opposite
sides. Both are *first-order* methods: the error over a fixed time shrinks
in proportion to `h`.

#### The Bouncing Ball

`demo_collision_and_physics` ends by dropping a ball from height 10 with a
step of 0.1 s and a *restitution* of 0.6, the fraction of speed kept in a
bounce:

```cpp
for (int step = 0; step < 16; step++) {
    integrate(ball, gravity, dt);
    if (ball.position.y < 0.0f) {           /* hit the floor */
        ball.position.y = 0.0f;
        ball.velocity.y = -ball.velocity.y * restitution;
    }
    std::cout << " (" << ball.position.y << ", " << ball.velocity.y << ")";
}
```

The response has two parts: a *position correction* (put the ball back on
the floor) and a *velocity response* (reflect the normal velocity, scaled
by the restitution). The loop bound records a fix to the course: an earlier
version ran 12 steps and ended in mid-air, although the documentation
promised a bounce. The comment in `main.cpp` now explains the 16: the drop
takes `√(2·10/9.81) = 1.43 s`.

The positions have a closed form. After `n` steps the velocity is
`v_n = −g h n`, and each step moves by the new velocity, so

    y_n = y₀ − g h² (1 + 2 + … + n) = y₀ − g h² n(n + 1)/2.

The exact solution at `t = nh` is `y₀ − g h² n²/2`. The difference,
`g h² n/2 = g h t/2`, grows linearly in time: the simulated ball runs
ahead of the real one by a distance proportional to `h`, the signature of a
first-order method.

**Example 11.7** (The course's collision demo). The program calls
`demo_collision_and_physics` itself, then recomputes the fall in `double`:

```text
--- Example 11.7: The course's collision demo
player vs wall overlap: yes
resolve by pushing player (-0.50, 0.00) (least-penetration axis)
bomb blast hits crate: yes
bomb blast hits wall : yes
bouncing ball (y, vy): (9.90, -0.98) (9.71, -1.96) (9.41, -2.94) (9.02, -3.92) (8.53, -4.91) (7.94, -5.89) (7.25, -6.87) (6.47, -7.85) (5.59, -8.83) (4.60, -9.81) (3.53, -10.79) (2.35, -11.77) (1.07, -12.75) (0.00, 8.24) (0.73, 7.26) (1.35, 6.28)
closed form: y13 = 1.07, first y < 0 at step 14 (t = 1.4 s), exact landing 1.43 s
lead over the exact fall at t = 1.4 s: 0.69 m = g h t / 2; rebound 0.6 * 13.734 = 8.24
```

The closed form reproduces step 13 (`10 − 0.0981·91 = 1.07`). Step 14
would reach `−0.30`, so the ball bounces at `t = 1.4 s`, before the exact
1.43 s, because it runs `9.81·0.1·1.4/2 = 0.69` m ahead. The rebound is
60% of `g·1.4 = 13.73`, which is 8.24. Free fall has no oscillation
(`hω = 0` in the language of the next section), so this error is harmless
and the method is stable at any step.

#### Exercises

**Exercise 11.7.** Show that explicit Euler from rest gives
`y_n = y₀ − g h² n(n − 1)/2`, and evaluate `y₁₃` for the demo's ball.

<details><summary>Answer</summary>

Explicit Euler moves with the old velocity `−g h (k − 1)` in step `k`, so
the sum is `g h² (0 + 1 + … + (n − 1))`. For `n = 13`,
`10 − 0.0981·78 = 2.3482`: exactly the semi-implicit value one step
earlier. Explicit Euler lags by one step where semi-implicit Euler leads.

</details>

**Exercise 11.8.** Run the demo at the 60 Hz step `h = 1/60`. In which
step does the ball first go below the floor?

<details><summary>Answer</summary>

Solve `n(n + 1)/2 ≥ y₀/(g h²) = 3669.7`, i.e. `n(n + 1) ≥ 7339.4`:
`85·86 = 7310` is too small, `86·87 = 7482` is enough. Step 86, at
`t = 1.4333 s`, against the exact 1.4278 s; the program confirms it with
the course's `float` code.

</details>

**Exercise 11.9.** With the course's earlier 12-step loop, what was the
last printed pair, and how far was the ball from the floor?

<details><summary>Answer</summary>

`(2.35, -11.77)`: step 12, at 1.2 s. The closed form gives
`10 − 0.0981·78 = 2.35` m above the floor; the bounce needs two more
steps, which is why the loop now runs 16.

</details>

### 11.2.2 The Oscillator Test

Free fall is too gentle to tell integrators apart. The standard test is the
*harmonic oscillator* `ẍ = −ω²x`, a mass on a spring with angular frequency
`ω`. Every smooth system looks like a set of such oscillators near
equilibrium (a resting stack of boxes, a rope, a car's suspension), so an
integrator that misbehaves on one oscillator misbehaves on all of them.
[§9.2.3](09-game-loop.md#923-choosing-the-step) previewed this analysis;
this section completes it.

#### Each Method Is a Matrix

For the oscillator the acceleration is linear in `x`, so one step of any of
our methods is a linear map of the state `(x, v)`, a 2×2 matrix `A(hω)`.
For semi-implicit Euler, `v' = v − hω²x` and `x' = x + hv'`, so

    x' = (1 − h²ω²) x + h v
    v' =      −hω² x + 1 v          A = [[1 − h²ω², h], [−hω², 1]].

Explicit Euler gives `A = [[1, h], [−hω², 1]]`. Running `n` steps
multiplies by `Aⁿ`, and `Aⁿ` grows or stays bounded according to the
*spectral radius* `ρ(A)`, the largest magnitude of `A`'s eigenvalues. If
`ρ > 1` some state grows like `ρⁿ` and the method is unstable; if both
eigenvalues have magnitude exactly 1 (and are distinct), nothing grows.
For a 2×2 matrix the eigenvalues solve `λ² − (tr A) λ + det A = 0`.

The book's code, following the course's theory companion, turns the
integrators into a class hierarchy with a virtual interface:

```cpp
class Integrator {
public:
    virtual ~Integrator() = default;
    virtual const char* name() const = 0;
    virtual State step(State s, double h, double w2) const = 0;
};
class SemiImplicitEuler final : public Integrator {   // the course's integrate()
public:
    const char* name() const override { return "semi-implicit Euler"; }
    State step(State s, double h, double w2) const override
    {
        const double v = s.v - h * w2 * s.x;
        return { s.x + h * v, v };
    }
};
```

The same interface serves simulation and analysis. Because the map is
linear, the columns of `A` are the images of the basis vectors, so
`matrix_of` calls `step({1, 0})` and `step({0, 1})`: the code *is* the
matrix. `final` lets the compiler devirtualize calls through a
`SemiImplicitEuler&` ([§5.3.2](05-polymorphism.md#532-devirtualization)).

**Example 11.8** (Each method is a matrix). The four methods at `ω = 1`,
`h = 0.1`, their determinants and spectral radii:

```text
--- Example 11.8: Each method is a matrix
explicit Euler       [[1.000000, 0.100000], [-0.100000, 1.000000]]  det 1.010000  rho 1.0049875621
semi-implicit Euler  [[0.990000, 0.100000], [-0.100000, 1.000000]]  det 1.000000  rho 1.0000000000
velocity Verlet      [[0.995000, 0.100000], [-0.099750, 0.995000]]  det 1.000000  rho 1.0000000000
RK4                  [[0.995004, 0.099833], [-0.099833, 0.995004]]  det 1.000000  rho 0.9999999931
```

Explicit Euler has eigenvalues `1 ± ihω`, so `ρ = √(1 + h²ω²) = √1.01 =
1.004988`: every step inflates the state by half a percent. Semi-implicit
Euler and velocity Verlet (a "half kick, drift, half kick" scheme: half a
velocity update, a full position update, the other half velocity update)
have `ρ = 1` exactly. The classical fourth-order Runge–Kutta method (RK4)
has `ρ = 1 − (hω)⁶/144 + …`, just below 1: it does not grow, but it
slowly damps. Rounded to six places it prints as 1.000000, which hides the
`7·10⁻⁹` that ten digits reveal.

#### The Stability Edge

Semi-implicit Euler's matrix has `det A = 1` and `tr A = 2 − h²ω²`. If
`|tr A| < 2`, the quadratic has complex conjugate roots whose product is
`det A = 1`, so both lie on the unit circle. `|2 − h²ω²| < 2` means
`0 < hω < 2`. At `hω = 2` the roots merge at −1, and beyond it they become
real with product 1, so one exceeds 1 in magnitude and the simulation
blows up, flipping sign every step. The condition is a contract between
the physics and the frame rate:

    semi-implicit Euler is stable iff hω < 2.

**Example 11.9** (The stability edge). Spectral radii on either side of the
edge, explicit Euler at a tiny step, 20 steps from `x = 1`, and the 60 Hz
limits:

```text
--- Example 11.9: The stability edge
semi-implicit Euler: rho(hw = 1.9) = 1.000000, rho(hw = 2.1) = 1.877328
explicit Euler:      rho(hw = 0.01) = 1.000050
20 steps from x = 1: max|x| = 3.2021 at hw = 1.9 (bound 3.2026), 6.327e+05 at hw = 2.1
at 60 Hz: stiffest stable w = 2/h = 120 rad/s (19.1 Hz); Nyquist pi/h = 188.5 rad/s (30 Hz)
```

At `hω = 2.1` the trace is `2 − 4.41 = −2.41` and the larger root is
`(2.41 + √(2.41² − 4))/2 = 1.877328`; twenty steps amplify by over
`6·10⁵`. At `hω = 1.9` the motion is bounded, but by 3.2 rather than 1:
close to the edge the numerical orbit is a long thin ellipse (the bound
`1/√(1 − (hω)²/4)` is derived in [§11.2.3](11-collision-physics.md#1123-energy-symplecticity-and-order)).
Explicit Euler, by contrast, is unstable for *every* `h > 0`; at
`hω = 0.01` it still grows by `5·10⁻⁵` per step.

At 60 Hz the stiffest spring semi-implicit Euler can simulate has
`ω = 2/h = 120 rad/s`, an oscillation of 19.1 Hz. The sampling theorem
would allow up to the Nyquist limit `ω < π/h = 188.5 rad/s` (30 Hz): the
integrator fails first, at 2/π ≈ 64 % of Nyquist. Stiff contacts and taut
ropes easily exceed 19 Hz, and [§11.4.2](11-collision-physics.md#1142-stiff-contacts)
shows the remedies.

#### Exercises

**Exercise 11.10.** Show that `det A = 1` for semi-implicit Euler and
`det A = 1 + h²ω²` for explicit Euler. Interpret both as areas.

<details><summary>Answer</summary>

`(1 − h²ω²)·1 − h·(−hω²) = 1` and `1·1 − h·(−hω²) = 1 + h²ω²`. A linear
map scales areas by `|det A|`. Semi-implicit Euler maps a patch of
phase space (`x, v` plane) to a patch of the same area; explicit Euler
inflates it by `1 + h²ω²` every step, which is its energy growth.

</details>

**Exercise 11.11.** With explicit Euler at `ω = 1`, `h = 0.1`, how many
steps until the energy has doubled?

<details><summary>Answer</summary>

The energy grows by exactly `1 + h² = 1.01` per step, because `A` is
`√1.01` times a rotation. `1.01ⁿ ≥ 2` gives `n ≥ ln 2/ln 1.01 = 69.66`,
so 70 steps, seven seconds of game time.

</details>

**Exercise 11.12.** A game runs physics at 120 Hz. What is the stiffest
stable spring for semi-implicit Euler?

<details><summary>Answer</summary>

`ω < 2/h = 240 rad/s`, about 38.2 Hz. Doubling the rate doubles the limit;
this is the cheapest remedy for stiffness, and the idea behind substeps.

</details>

### 11.2.3 Energy, Symplecticity and Order

A stable method can still drift, and energy errors are visible: a
pendulum that swings higher every cycle, an orbit that spirals in.

#### Phase-Space Area and Energy

The *phase space* of the oscillator is the `(x, v)` plane, and the exact
motion traces an ellipse in it on which `E = (v² + ω²x²)/2` is constant.
Liouville's theorem says the exact flow preserves area in phase space. A
method whose map preserves that structure is *symplectic*; for one degree
of freedom the condition is exactly `det A = 1`. Semi-implicit Euler and
Verlet are symplectic; explicit Euler (`det > 1`) and RK4 (`det < 1`) are
not. Picture phase space as dough: the exact motion kneads it without
changing its area, explicit Euler also inflates it so that orbits spiral
outward, and RK4 slowly deflates it.

**Example 11.10** (Energy over a long run). The relative energy error of
each method at `ω = 1`, `h = 0.1`, starting from `(1, 0)`:

```text
--- Example 11.10: Energy over a long run
oscillator w = 1, h = 0.1, from (x, v) = (1, 0): |E/E0 - 1|
method                  n = 1e3    n = 1e5 max n <= 1e3
explicit Euler         2.10e+04         --     2.10e+04
semi-implicit Euler    4.26e-02   1.75e-02     5.26e-02
velocity Verlet        5.52e-04   2.37e-03     2.50e-03
RK4                    1.39e-05   1.39e-03     1.39e-05
```

Explicit Euler multiplies the energy by exactly 1.01 per step, so after
1000 steps the error is `1.01¹⁰⁰⁰ − 1 ≈ 2.10·10⁴` (the program stops it
there). The symplectic methods' errors go up and down inside a fixed band:
5.26% for semi-implicit Euler, 0.25% for Verlet. RK4 is far more accurate
at first, but its error grows 100-fold from `10³` to `10⁵` steps: it
drifts.

#### The Shadow Hamiltonian

Why do the symplectic errors stay in a band? *Backward error analysis*
answers: a symplectic method does not conserve the true energy, but it
exactly conserves a nearby *modified* or *shadow Hamiltonian*. For
semi-implicit Euler on the oscillator it is

    H̃ = v² + ω² x² − h ω² x v.

To check it, write `H̃ = zᵀQz` with `z = (x, v)` and
`Q = [[ω², −hω²/2], [−hω²/2, 1]]`; then `AᵀQA = Q` (Exercise 11.13), so
`H̃` is the same after every step. Its level set is an ellipse, slightly
tilted relative to the true energy's. The numerical solution runs exactly
around the tilted ellipse, and the true energy `2E = H̃ + hω²xv` varies as
the point moves around it.

The band follows. With `ω = 1` and the start `(1, 0)`, `H̃ = 1`. On the
ellipse `x² + v² − hxv = 1`, the product `xv` is largest where `x = v`,
giving `x²(2 − h) = 1`, and smallest where `x = −v`, giving
`x²(2 + h) = 1`. So `2E = 1 + hxv` ranges over

    1 − h/(2 + h)  ≤  E/E₀  ≤  1 + h/(2 − h).

At `h = 0.1` the upper edge is `0.1/1.9 = 5.26·10⁻²`, the measured maximum.
For general `ω` replace `h` by `hω`. The same quadratic-form argument
bounds the position: on `H̃ = ω²` (start `(1, 0)`) the largest `|x|` is
`1/√(1 − (hω)²/4)`, the bound quoted in Example 11.9.

**Example 11.11** (The shadow Hamiltonian). `H̃` over `10⁵` steps, and the
two edges of the energy band:

```text
--- Example 11.11: The shadow Hamiltonian
H~ = v^2 + w^2 x^2 - h w^2 x v: max drift over 1e5 steps 2.05e-14
E/E0 - 1 over 1e5 steps: max +5.2632e-02 (h/(2-h) = 5.2632e-02), min -4.7619e-02 (-h/(2+h) = -4.7619e-02)
```

The shadow Hamiltonian changes by `2·10⁻¹⁴` in a hundred thousand steps,
which is accumulated rounding error, about a hundred units in the last
place. The energy band is reproduced to five digits at both ends. The
error of a symplectic method is a *wobble*, not a *drift*.

#### Order Is Not Everything

The *order* of a method is the power of `h` in its global error over a
fixed time: Euler is first order, Verlet second, RK4 fourth. Higher order
means better accuracy over short times. Over long times what matters is
whether the error accumulates.

For Verlet the same analysis gives the conserved form
`(1 − h²ω²/4)ω²x² + v²`, and from `(1, 0)` the energy stays in
`[1 − h²ω²/4, 1]`, a band of width `h²/4 = 0.0025` at `ω = 1`. For RK4,
the amplification factor on the oscillator is the polynomial
`R(z) = 1 + z + z²/2 + z³/6 + z⁴/24` at `z = ihω`, and expanding

    |R(ihω)|² = 1 − (hω)⁶/72 + (hω)⁸/576

shows that the energy shrinks by the factor `1 − h⁶/72` every step (at
`ω = 1`). The decay is geometric, `(1 − h⁶/72)ⁿ`, and looks linear, `n h⁶/72`,
while that product is small: `1.39·10⁻⁵` after `10³` steps and
`1.39·10⁻³` after `10⁵`.

**Example 11.12** (Order is not everything). Verlet's band, RK4's loss
against `n h⁶/72`, and the step at which RK4's loss first exceeds Verlet's
worst error:

```text
--- Example 11.12: Order is not everything
Verlet: min E/E0 - 1 = -2.5000e-03 (-h^2/4 = -2.5000e-03), max <= 0
RK4:    |E/E0 - 1| = 1.387e-05 at 1e3 (1e3 h^6/72 = 1.389e-05), 1.386e-03 at 1e5 (1e5 h^6/72 = 1.389e-03)
RK4's loss first exceeds Verlet's worst error h^2/4 at n = 180451 (18/h^4 = 180000)
```

The crossing is where `n h⁶/72 = h²/4`, that is `n = 18/h⁴`, about
`1.8·10⁵` steps here. Before it RK4 is more accurate; after it RK4 keeps
losing energy while Verlet stays in its band. The course's theory companion
says RK4 "decays linearly forever" and compares the two at `10⁵` steps as
if Verlet had already won; precisely, the decay is geometric, and at `10⁵`
steps RK4's `1.39·10⁻³` is still below Verlet's `2.37·10⁻³`. The lesson
survives: a bounded error beats a secular one *eventually*, and sooner for
stiffer modes, since the crossing scales as `(hω)⁻⁴`. Cost decides the
rest: RK4 evaluates the force four times per step, Verlet and semi-implicit
Euler once, and engines ship the cheap symplectic methods. Think of two
clocks: one wanders a few seconds either way each day but never drifts,
the other is precise but loses a tenth of a second a day. For a month the
second wins; for a decade the first does.

#### Exercises

**Exercise 11.13.** Verify `AᵀQA = Q` for semi-implicit Euler, with `A`
and `Q` as above.

<details><summary>Answer</summary>

Multiply out symbolically, or check numerically at any `h` and `ω²`. The
program does the latter at `h = 0.37`, `ω² = 2.3` and finds all three
independent entries equal to 12 digits. Symbolically, the `(2,2)` entry
is `h²ω² − 2h·hω²/2 + 1 = 1`, and the others work the same way.

</details>

**Exercise 11.14.** Predict the energy band of semi-implicit Euler at
`h = 0.05`, `ω = 1`, from `(1, 0)`.

<details><summary>Answer</summary>

`[−h/(2 + h), h/(2 − h)] = [−0.02439, +0.02564]`. Halving the step halves
the band: the error is first order, but bounded. The program measures the
band over `2·10⁴` steps.

</details>

**Exercise 11.15.** Why does the crossing step `18/h⁴` not mean that RK4 is
the right choice for a game that runs only ten minutes?

<details><summary>Answer</summary>

The estimate is for `ω = 1`. For a stiffer mode with `hω = 0.5` the
crossing is at `18/(hω)⁴ = 288` steps, under five seconds at 60 Hz, and
RK4 costs four force evaluations per step.

</details>

## 11.3 Convex Collision: SAT, Minkowski and GJK

Rotated boxes, triangles and other polygons need a general method. This
sub chapter derives three views of one question and shows that they agree.
A set is *convex* if the segment between any two of its points stays
inside it: a box, a disc and a capsule are convex, an L-shape is not, and
non-convex shapes are split into convex pieces.

### 11.3.1 The Separating Axis Theorem

The separating axis theorem (SAT) generalizes the "look from the front
and from the side" test of [§11.1.1](11-collision-physics.md#1111-axis-aligned-bounding-boxes)
to any convex polygons.

#### Separating Lines

Two disjoint *compact* convex sets (closed and bounded, like every game
shape) can always be separated by a straight line that touches neither:
the separating hyperplane theorem, whose infinite-dimensional form is the
Hahn–Banach theorem. Compactness matters: two open half-planes with a
common border are disjoint, but only a line touching both separates them.
Project both shapes onto the *normal* of a separating line, the *axis*,
and their shadows are disjoint intervals, so a 2D question becomes 1D
interval tests like those of `aabb_overlap`.

For polygons only finitely many axes need testing: if two convex polygons
are disjoint, a separating line parallel to one of their edges exists. The
candidate axes are the edge normals of both polygons; for two axis-aligned
boxes they are `(1, 0)` and `(0, 1)`, which is why `aabb_overlap` tests
two axes.

**Example 11.13** (A separating axis between two triangles). Triangle A
has vertices `(0,0), (2,0), (0,2)`; triangle B has `(1.2,1.2), (3,1), (1,3)`.
Their bounding boxes `[0,2]²` and `[1,3]²` overlap, but the triangles do
not.

```text
--- Example 11.13: A separating axis between two triangles
bounding boxes [0,2]^2 and [1,3]^2 overlap; SAT overlap -0.2828 on axis (0.7071, 0.7071)
separated: yes; GJK agrees: yes
```

The separating axis is the normal of A's hypotenuse, `(1, 1)/√2`. On it,
A projects to `[0, 2/√2]` and B to `[2.4/√2, 4/√2]`, a gap of
`0.4/√2 = 0.2828`. A box test alone would have reported a contact.

#### Projections and the Minimum Translation Vector

The SAT routine of the book's program, following the theory companion,
loops over the edges of both polygons, builds each unit normal, projects
all vertices of both polygons onto it and records the overlap
`min(maxA − minB, maxB − minA)`:

```cpp
for (const Polygon* p : { &a, &b }) {          // edges of both polygons
    const auto& q = p->points();
    for (std::size_t i = 0; i < q.size(); ++i) {
        V2 e = q[(i + 1) % q.size()] - q[i];
        V2 n = V2{ e.y, -e.x } * (1.0 / len(e)); // unit edge normal
        /* ... project a and b onto n, o = min(amax - bmin, bmax - amin) ... */
        if (o < best) { best = o; axis = n; }
    }
}
```

The range-for over `{ &a, &b }` iterates a
`std::initializer_list<const Polygon*>`. A negative overlap on any axis proves separation. If every
overlap is positive the shapes intersect, and the axis with the smallest
overlap gives the MTV, exactly what `aabb_penetration` computes for its
two axes. The axis must be a *unit* vector for the overlap to be a
distance (Exercise 11.16). Projecting `n + m` vertices onto `n + m` axes
costs `O((n + m)²)`; visiting the axes in angular order lets the extreme
vertex of each polygon advance monotonically (the "rotating calipers"
idea), which brings the cost to `O(n + m)`.

The routine returns a `std::pair<double, V2>`, and callers unpack it with
a *structured binding*, `auto [overlap, axis] = sat(a, b);` (C++20
[dcl.struct.bind]), which introduces two names for the members of an
unnamed copy of the pair.

**Example 11.14** (SAT reproduces `aabb_penetration`). The player and the
wall of Example 11.2 as four-vertex polygons:

```text
--- Example 11.14: SAT reproduces aabb_penetration
SAT: overlap 0.50 along (1, 0); aabb_penetration: (-0.50, 0.00)
```

The SAT overlap is 0.5 along the x axis, the course's push length. The sign
of the direction depends on which polygon's edge produced the axis; an
engine orients the MTV from `b` toward `a`, as the course's function does.

#### Exercises

**Exercise 11.16.** What changes if the SAT code forgets to normalize the
edge normal?

<details><summary>Answer</summary>

The verdict does not change, since scaling an axis scales both intervals
and the gap by the same positive factor. The depth does: for the triangles
of Example 11.13 the raw normal `(2, 2)` gives `−0.8` instead of
`−0.2828`, and the MTV comparison across axes of different lengths picks
the wrong axis.

</details>

**Exercise 11.17.** How many axes does SAT need for two oriented boxes in
2D? For two oriented boxes in 3D?

<details><summary>Answer</summary>

In 2D, four: each box has two distinct edge normals. In 3D, fifteen: three
face normals of each box, plus the nine cross products of an edge
direction of one box with an edge direction of the other. Those extra axes
are the face normals of the 3D Minkowski difference formed by pairs of
edges, the case where two boxes meet edge to edge.

</details>

### 11.3.2 The Minkowski Difference

A change of viewpoint turns the pair of shapes into one shape, and the
collision question into a question about one point.

#### Collision as a Point Query

The *Minkowski difference* of two sets is the set of all differences of
their points:

    A ⊖ B = { a − b : a ∈ A, b ∈ B }.

Two facts make it central. First, `A` and `B` share a point exactly when
some `a − b` is zero, so

    A ∩ B ≠ ∅  ⇔  0 ∈ A ⊖ B.

Second, if `A` and `B` are convex then so is `A ⊖ B`; for two convex
polygons it is the convex hull of all `n·m` vertex differences. Collision
detection becomes "is the origin inside this convex polygon?", and the
penetration depth is the origin's distance to the boundary of `A ⊖ B`:
moving `A` by a vector `t` moves `A ⊖ B` by `t`, and the shortest `t`
that pushes the boundary past the origin is the distance to that boundary.

An everyday picture: to ask whether a sofa fits through a doorway, shrink
the sofa to a point and fatten the door frame by the sofa's shape. The
question about two shapes becomes a question about a point and one
fattened shape. The same trick underlies the swept test of
[§11.4.1](11-collision-physics.md#1141-tunnelling-and-continuous-collision)
and the configuration spaces of robot path planning.

The book's program builds `A ⊖ B` as the convex hull of the differences
(Andrew's monotone chain, which pops points that turn clockwise, tested
with the 2D cross product of [§3.2.1](03-game-math.md#321-dot-and-cross-products)) and takes the origin's smallest signed
distance to its edges, positive inside.

**Example 11.15** (The Minkowski difference of two boxes). The player
`[0,2]²` minus the wall `[1.5,4]×[0,4]`:

```text
--- Example 11.15: The Minkowski difference of two boxes
16 differences -> hull of 4 vertices: (-4.0, -4.0) (0.5, -4.0) (0.5, 2.0) (-4.0, 2.0)
origin depth inside A - B: 0.50
```

For two boxes the difference is the box `[minA − maxB, maxA − minB]` on
each axis: `[0 − 4, 2 − 1.5] × [0 − 4, 2 − 0]`; the other twelve
differences lie inside it or on its edges. The origin is 0.5 from the edge
`x = 0.5`, the MTV again. The origin's distances to the four sides are the
course's four push distances: `aabb_penetration` measures `A ⊖ B` without
building it.

#### Why SAT and Minkowski Agree

The edges of `A ⊖ B` are copies of the edges of `A` and of `−B`, sorted
by angle, and negating `B` only flips its normals. So the edge normals of
`A ⊖ B` are exactly the SAT axes. The SAT overlap on an axis `n̂` is the distance from the origin to the
supporting line of `A ⊖ B` with normal `n̂`, and SAT's minimum over axes
is the origin's distance to the nearest edge. The two methods are one
computation seen from two sides, and they must agree on both the verdict
and the depth.

**Example 11.16** (SAT and Minkowski agree). The theory companion's
experiment: 3000 random convex polygon pairs, with 3 to 7 vertices each,
from `std::mt19937` seeded with 2024.

```text
--- Example 11.16: SAT and Minkowski agree
3000 random convex polygon pairs (1072 overlapping): SAT == Minkowski on 3000
SAT depth == origin depth in A - B on 1072/1072; hull has n + m vertices in 3000/3000
```

The verdicts agree on every pair, and on all 1072 overlapping pairs the
depths agree to `10⁻⁹`. The counts are reproducible only with libstdc++:
the engine's output sequence is fixed by the standard (C++20
[rand.eng.mers]), but `std::uniform_real_distribution` may map it
differently on another library
([§15.2.2](15-mini-game.md#1522-random-numbers-you-can-replay)).

#### Exercises

**Exercise 11.18.** What is the Minkowski difference of two discs with
centres `c₁, c₂` and radii `r₁, r₂`? Relate it to `circle_overlap`.

<details><summary>Answer</summary>

The disc centred at `c₁ − c₂` with radius `r₁ + r₂`. The origin is inside
it exactly when `|c₁ − c₂| < r₁ + r₂`, which is `circle_overlap`'s test.

</details>

**Exercise 11.19.** Why does `A ⊖ B` of an `n`-gon and an `m`-gon have
at most `n + m` vertices, not `n·m`?

<details><summary>Answer</summary>

Its boundary is traced by merging the two edge sequences in angular order,
each edge used once, so it has at most `n + m` edges. Fewer occur when an
edge of `A` is parallel to an edge of `B` and the two merge. The random
polygons of Example 11.16 have `n + m` vertices in all 3000 pairs.

</details>

### 11.3.3 GJK and Support Functions

Building `A ⊖ B` costs `O(nm log nm)`, and SAT needs a list of axes. GJK,
due to Gilbert, Johnson and Keerthi (1988), needs neither.

#### Support Functions as an Interface

The *support function* of a convex shape returns its farthest point in a
given direction: `s_A(d) = argmax_{p ∈ A} p·d`. For a polygon it is the
vertex with the largest dot product; for a disc, the centre plus the
radius along `d̂`. The support function of the Minkowski difference
follows from the definition without building anything:

    s_{A⊖B}(d) = s_A(d) − s_B(−d),

because maximizing `(a − b)·d` means maximizing `a·d` and minimizing
`b·d`. A shape is fully described, for GJK's purposes, by one function, so
the natural C++ design is an abstract class with one pure virtual member:

```cpp
class ConvexShape {
public:
    virtual ~ConvexShape() = default;
    virtual V2 support(V2 d) const = 0;   // farthest point in direction d
};
class Polygon final : public ConvexShape {
public:
    V2 support(V2 d) const override
    {
        return *std::max_element(pts_.begin(), pts_.end(),
                                 [d](V2 a, V2 b) { return dot(a, d) < dot(b, d); });
    }
    /* ... */
};
class Disc final : public ConvexShape {
public:
    V2 support(V2 d) const override { return c_ + d * (r_ / len(d)); }
    /* ... */
};
```

The lambda passed to `std::max_element` is its "less than" and captures
`d` by value; the virtual destructor makes deleting a shape through a
`ConvexShape*` well defined (C++20 [expr.delete]). Against a
`std::variant<Polygon, Disc>` with `std::visit`, the virtual interface is
open (a new shape needs no change to GJK), while the variant is closed but
stores shapes by value; [§5.4.1](05-polymorphism.md#541-closed-sets-with-stdvariant)
weighs the same trade-off for a closed set of shapes.

**Example 11.17** (Support functions). Two support points, the object
sizes under the Itanium ABI, and the Minkowski support identity checked
against brute force over all 12 vertex differences of a square and a
triangle:

```text
--- Example 11.17: Support functions
square support(1, 0.3) = (2, 2); disc r=3 support(1, 1) = (2.1213, 2.1213)
sizeof: Polygon 32 (vptr + vector), Disc 32 (vptr + V2 + double)
s_A(d) - s_B(-d) matches the brute-force maximum over 12 differences in 1000/1000 directions
```

Each object starts with an 8-byte pointer to its class's virtual table
([§5.2.1](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable)),
and libstdc++'s `std::vector` is three pointers (begin, end, end of
capacity), so `Polygon` is 32 bytes; `Disc` is the vptr, a 16-byte `V2`
and a `double`. The `(1, 1)` support of the disc is `3·(1, 1)/√2`.

#### Walking the Simplex

GJK searches for the origin inside `A ⊖ B` using only support points. It
keeps a *simplex*, the simplest shape spanned by up to three points (a
point, a segment or a triangle in 2D), whose vertices are support points of
`A ⊖ B`:

1. Start with one support point `a`; search toward the origin, `d = −a`.
2. Get a new support point in direction `d`. If it is not past the origin
   (`a·d < 0`), the farthest point of `A ⊖ B` toward the origin falls
   short of it, so the origin is outside: no collision.
3. Add the point. For a segment, the next direction is the segment's
   normal facing the origin. For a triangle, test the origin against the
   two new edges: if it lies outside one, drop the opposite vertex and
   search along that edge's normal; if it lies outside neither, the
   triangle contains the origin: collision.

It is like hunting a coin with a device that reports only the farthest
reachable point in the direction you point it: you point toward the coin
and close in with triangles until the coin is caught inside one or proved
out of reach.

**Example 11.18** (GJK on random pairs). The same 3000 polygon pairs, and
3000 disc–polygon pairs checked against an exact distance computation:

```text
--- Example 11.18: GJK on random pairs
3000 polygon pairs: SAT == GJK on 3000, GJK iterations <= 5 (mean 1.72)
disc vs polygon: GJK agrees with the exact distance on 3000/3000, iterations <= 5
```

GJK agrees with SAT on every pair within five iterations. The disc shows
its advantage: a disc has no edges, so SAT has no finite axis list, but GJK
needs only a support function. Capsules and convex hulls of meshes plug in
the same way, which is why GJK, with the Expanding Polytope Algorithm (EPA)
for depth, is the narrow phase of most physics engines.

#### Exercises

**Exercise 11.20.** Add a capsule, the set of points within `r` of a
segment `ab`, as a `ConvexShape`, and test it against polygons with the
same `gjk`.

<details><summary>Answer</summary>

`support(d) = (dot(a, d) > dot(b, d) ? a : b) + d * (r / len(d))`: the
segment's support plus the disc's. The program's `Capsule` agrees with an
exact segment-to-polygon distance on all 2000 random pairs it tests, with
no change to `gjk`.

</details>

**Exercise 11.21.** `gjk` takes `const ConvexShape&`. Could it take
`ConvexShape` by value?

<details><summary>Answer</summary>

No. No object of an abstract class can be created except as a base
subobject (C++20 [class.abstract]), so such a function could be declared
but never defined or called. Even for a concrete base, a by-value parameter
would *slice* the derived object to its base part and lose the override
([§5.1.3](05-polymorphism.md#513-destruction-slicing-and-type-queries)).
Polymorphism in C++ works through references and pointers; alternatively,
make `gjk` a template on the two shape types and lose nothing but the
open set of shapes.

</details>

## 11.4 When Sampling Fails

A simulation looks at the world once per step, like a film camera. Two
failures follow: objects that move too far between frames, and forces that
change too fast.

### 11.4.1 Tunnelling and Continuous Collision

All the tests so far are *discrete*: they look only at sample times.

#### Fast Objects and Thin Walls

If an object moves farther in one step than its own size plus the
obstacle's thickness, it can be in front of the wall at one sample and
behind it at the next, and no overlap test ever fires. This is
*tunnelling*; [§9.1.3](09-game-loop.md#913-variable-time-steps-and-their-failures)
showed a frame-time hitch causing it. The mini game's player moves two
tiles per frame and carries the same risk on a grid.

**Example 11.19** (A bullet through a wall). A bullet one unit wide moves
at 600 units/s toward a wall two units thick, at 60 Hz, then with four
substeps per frame:

```text
--- Example 11.19: A bullet through a wall
600 units/s at 60 Hz = 10 units per step; bullet 1 wide, wall 2 thick
1 substep:  no hit in 6 frames (tunnelled from x = 43 to x = 53)
4 substeps: hit at substep 19 (displacement 2.5 < 3)
```

A hit is guaranteed only if the per-step displacement is below the
combined size, here `1 + 2 = 3`. Four substeps achieve it, at four times
the cost.

#### Time of Impact

*Continuous collision detection* (CCD) solves for the moment of contact
instead of sampling. For a moving box against a fixed box, the Minkowski
picture reduces the problem to a ray: fatten the target by the mover's
size and trace the mover's corner along its displacement. The ray crosses
each axis's *slab* (the strip between two parallel faces) during an
interval of `t`; it is inside the box when it is inside all slabs at
once, from the latest entry to the earliest exit. That is the *slab
method*:

```cpp
static std::optional<Hit> sweep_aabb(const AABB& a, Vec2 move, const AABB& b);
```

`std::optional<Hit>` (C++17) holds a `Hit` or nothing, replacing a
sentinel such as `t = −1` that callers must remember. A zero component of
`move` would divide by zero: IEEE arithmetic gives an infinity, but the
standard leaves division by zero undefined (C++20 [expr.mul]) and
`-fsanitize=float-divide-by-zero` reports it, so the function treats that
case separately.

**Example 11.20** (Time of impact by the slab method). The bullet's last
discrete step, and a diagonal move of a unit box:

```text
--- Example 11.20: Time of impact by the slab method
bullet [43,44] moving +10 against wall [50,52]: t = 0.600, contact at x = 50.0, normal (-1, 0)
unit box moving (8, 4) toward [5,9]x[2,9]: t = 0.500, normal (-1, 0); moving (8, -4): miss
```

The bullet's leading edge at 44 must travel 6 of its 10 units to reach the
wall at 50, so `t = 0.6`. For the diagonal move the y slab is entered at
`t = 0.25` and the x slab at `t = 0.5`; the later entry is the contact,
on the wall's left face. Moving by `(8, −4)`, the box heads away from the
target in y: the y slab is occupied only for t between −2.25 and −0.25,
before the move starts, so the latest entry (0.5) comes after the
earliest exit and the function reports a miss. Conservative advancement and
swept SAT extend the idea to rotating convex shapes.

#### Exercises

**Exercise 11.22.** Why is substepping alone not a complete cure for
tunnelling?

<details><summary>Answer</summary>

Its cost grows with the fastest speed, which is often unbounded
(explosions), and it covers only speeds anticipated in advance. CCD
handles any speed with one sweep per pair.

</details>

**Exercise 11.23.** At 60 Hz, what is the fastest a 0.2-unit projectile
may move to be sure of hitting a 0.5-unit wall with discrete tests?

<details><summary>Answer</summary>

The per-step move must stay below `0.2 + 0.5 = 0.7`, so
`v < 0.7·60 = 42` units/s.

</details>

**Exercise 11.24.** Compute the time of impact of the unit box at the
origin moving by `(6, 6)` against `[4,8]×[5,8]`.

<details><summary>Answer</summary>

Fatten the target to `[3,8]×[4,8]` for the corner. The x slab is entered
at `3/6 = 0.5`, the y slab at `4/6 ≈ 0.667`; the later entry wins, so
`t = 2/3` on the bottom face, normal `(0, −1)`.

</details>

### 11.4.2 Stiff Contacts

The second failure: forces that vary faster than the step can follow.

#### Resting Contact and Jitter

Let the course's bouncing ball run on. Its bounces shrink, but it never
comes to rest. Once the rebound speed drops below `g h`, every step
starts with upward velocity `v`, gravity turns it into `v − gh < 0`, the
ball sinks below the floor, and the bounce reflects it to `0.6(gh − v)`.
The velocity settles at the fixed point of that map:

    v* = e (g h − v*)  ⇒  v* = e g h/(1 + e).

**Example 11.21** (Resting contact never rests). The demo's loop extended to
310 steps, and the same loop with a rest threshold:

```text
--- Example 11.21: Resting contact never rests
after 310 steps: y = 0.00, vy = 0.3679, floor contacts in the last 10 steps: 10
fixed point of v -> 0.6 (g h - v): v* = e g h / (1 + e) = 0.3679
with 'if rebound < g h then rest': asleep at step 46 after 5 contacts
```

The ball shows `y = 0.00` and looks at rest, but it hits the floor every
step, at `0.6·0.981/1.6 = 0.3679`. Each contact can fire a "landed" event
on the event bus of [Chapter 10](10-events-input.md#101-decoupling-systems-with-events) or play a sound. Engines put resting bodies to
*sleep* below a velocity threshold, or solve resting contact as a
constraint rather than as a sequence of bounces.

#### Stiff Springs and Substepping

Many engines model contact as a stiff *penalty spring* that pushes
overlapping bodies apart. Stiffness means a high `ω`, and the stability
edge of [§11.2.2](11-collision-physics.md#1122-the-oscillator-test) then
bites: at 60 Hz semi-implicit Euler fails above 120 rad/s.

**Example 11.22** (Stiff springs and substeps). A spring with `ω = 150`
rad/s for one second at 60 Hz, with one and with two substeps per frame:

```text
--- Example 11.22: Stiff springs and substeps
w = 150 rad/s at 60 Hz: h w = 2.50, rho = 4.0000, max|x| over 1 s = 1.77e+36
2 substeps: h w = 1.250, max|x| over 1 s = 1.2810 (bound 1/sqrt(1 - (h w)^2/4) = 1.2810)
```

At `hω = 2.5` the trace is `2 − 6.25 = −4.25` and the eigenvalues are
`−4` and `−0.25`: one second multiplies the error by about `4⁶⁰ ≈ 10³⁶`.
Two substeps halve `h`, and the motion stays on its shadow ellipse, bounded
by `1/√(1 − 1.25²/4) = 1.2810` as derived in
[§11.2.3](11-collision-physics.md#1123-energy-symplecticity-and-order).
The remedies, in rising sophistication: substepping (a smaller `h`),
implicit integration (solve for the end-of-step force, stable at any `h`),
and position-based dynamics (PBD and its compliant form XPBD), which
project positions onto constraints and avoid stiff springs altogether.
The stability condition `hω < 2` belongs to the physics and the frame rate
together.

#### Exercises

**Exercise 11.25.** At 60 Hz with restitution 0.6, at what velocity does
the never-resting ball jitter?

<details><summary>Answer</summary>

`v* = 0.6·9.81/60/1.6 = 0.0613` units/s. A smaller step shrinks the jitter
but never removes it; the program reaches the fixed point after
3000 steps.

</details>

**Exercise 11.26.** How many substeps per 60 Hz frame does semi-implicit
Euler need for a spring with `ω = 400` rad/s?

<details><summary>Answer</summary>

`hω/k < 2` with `hω = 400/60 = 6.67` gives `k > 3.33`, so four substeps.

</details>

## Further reading

- C. Ericson, *Real-Time Collision Detection*, Morgan Kaufmann, 2005.
- E. G. Gilbert, D. W. Johnson and S. S. Keerthi, *A Fast Procedure for
  Computing the Distance Between Complex Objects in Three-Dimensional
  Space*, IEEE Journal of Robotics and Automation, 1988.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- I. Millington, *Game Physics Engine Development*, 2nd ed., Morgan
  Kaufmann, 2010.
- M. Müller, B. Heidelberger, M. Hennix and J. Ratcliff, *Position Based
  Dynamics*, Journal of Visual Communication and Image Representation,
  2007.
- M. Macklin, M. Müller and N. Chentanez, *XPBD: Position-Based Simulation
  of Compliant Constrained Dynamics*, Proceedings of Motion in Games, 2016.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
