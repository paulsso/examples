# Chapter 3 — Game Math

Every frame a game engine does arithmetic on positions, velocities and
orientations. A character moves by adding its velocity times the time step
to its position; a camera moves the whole world into its own frame; a
turret aims by composing its rotation with that of the tank it sits on.
Underneath sits a small library of vector and matrix types, the most
heavily used code in an engine, and the place where C++'s operator
overloading first earns its keep: `pos += vel * dt` reads like the physics
it implements.

This chapter builds that library from the course's own code in `main.cpp`:
the `Vec2` struct with its free operators, `dot`, `cross2d`, `lerp`,
`clampf`, `deg_to_rad`, and the `Mat3` transform type. On the language
side it covers aggregates, default member initializers, how overloaded
operators are found, value semantics, and what the ABI does with a small
struct passed by value. On the mathematical side it explains why a 2D
engine uses 3×3 matrices, why transform order matters, how to invert a
camera transform without dividing, and why 3D engines store rotations as
unit quaternions, the same group as the spin-1/2 rotations of quantum
mechanics.

After this chapter you can write a value type that behaves like a
built-in number, predict which overloaded operator a call selects, compose
and invert 2D transforms, explain gimbal lock, and rotate and interpolate
3D orientations with quaternions without falling into the sign trap of the
double cover. It builds on [Chapter 1](01-from-c-to-cpp.md) (references,
overloading) and [Chapter 2](02-classes-raii.md) (classes and member
functions); [Chapter 4](04-templates-stl.md) generalizes these types with
templates, and the later engine chapters use them everywhere:
[Chapter 9](09-game-loop.md)'s render interpolation is a `lerp`, and
[Chapter 11](11-collision-physics.md)'s collision tests are `dot` and
`clampf`.

All examples come from `book/examples/ch03.cpp`, which includes `main.cpp`
and checks every number quoted here. It runs under AddressSanitizer and
UndefinedBehaviorSanitizer on x86-64 Linux with GCC 13.3 and libstdc++.

## 3.1 Vectors as Value Types

A 2D vector is a pair of numbers with arithmetic. This sub chapter shows
how the course spells it in C++ and why: a plain struct rather than a class
with getters, and free operators so that `2 * v` and `v * 2` both work.

### 3.1.1 The Vec2 Struct

The whole type, from `main.cpp`:

```cpp
struct Vec2 {
    float x = 0.0f;
    float y = 0.0f;

    float length() const { return std::sqrt(x * x + y * y); }

    Vec2 normalized() const
    {
        float len = length();
        if (len == 0.0f) return {};
        return { x / len, y / len };
    }
};
```

#### A Plain Struct with Default Member Initializers

The members carry *default member initializers* (C++20 [class.mem]): the
`= 0.0f` after each declaration. Any constructor that does not mention a
member initializes it from that expression, including the implicit default
constructor. So `Vec2 v;` in a function body is the zero vector. In C,
`struct vec2 v;` inside a function is *indeterminate*: it holds whatever
bytes were on the stack, and reading it is a bug (the C book, §3.1.1 makes
the same point for local arrays). A C struct is a blank form; a `Vec2` is a
form with "0" pre-printed in every box. Both are still just paper: no
hidden fields and no bookkeeping.

Because `Vec2` declares no constructors, has only public data members and
no virtual functions, it is an *aggregate* (C++20 [dcl.init.aggr]),
initialized member by member from a braced list: `Vec2{3, 4}` sets both
members, and `Vec2{3}` sets `x` and leaves `y` to its default member
initializer. (Since C++14 default member initializers no longer stop a
class from being an aggregate.)

Three properties from C++20 [class.prop] describe `Vec2` to the compiler.
It is *trivially copyable*: copying it is copying its bytes, so
`std::memcpy` into a GPU upload buffer is legal. It is *standard-layout*,
laid out exactly like the C struct `struct { float x, y; }`. It is not
*trivially default constructible*, because the initializers give the
default constructor work to do. That is the price of the zero default:
`new Vec2[1000000]` writes a million pairs of zeros, where a trivial C
struct would be left uninitialized for free.

**Example 3.1** (What kind of type Vec2 is). The program asks the type
traits of `<type_traits>` about `Vec2` and constructs it three ways.

```cpp
Vec2 z{};
Vec2 p{ 3.0f };
Vec2 d;          // default-initialized: the member initializers still run
```

```text
--- Example 3.1: What kind of type Vec2 is
sizeof(Vec2) = 8, alignof(Vec2) = 4
aggregate: yes, trivially copyable: yes, standard layout: yes
trivially default constructible: no
Vec2{} = (0, 0), Vec2{3} = (3, 0), Vec2 d; gives (0, 0)
```

Eight bytes, four-byte alignment, no padding: exactly two `float`s.

#### Member Functions: length and normalized

`length` and `normalized` are member functions because the vector is their
only operand. Both are marked `const`, which makes `this` a pointer to
`const Vec2` inside them: they promise not to change the vector, so they
can be called on a `const Vec2`
([§2.1.2](02-classes-raii.md#212-encapsulation-and-invariants)). Leaving
`const` off is a classic mistake
that surfaces later, when a `const Vec2&` parameter refuses to call
`v.length()`.

`length` computes the *Euclidean norm*

    |v| = √(x² + y²)

and `normalized` divides by it to get a *unit vector*, one of length 1
pointing the same way. A unit vector is a pure direction, the thing you
want for "which way is the player facing". The zero vector has no
direction, so `normalized` returns it unchanged instead of dividing by
zero and returning a NaN vector that would poison every later
computation.

**Example 3.2** (Length and normalization). The 3-4-5 triangle gives exact
answers to check against.

```text
--- Example 3.2: Length and normalization
length of (3, 4) = 5.00, normalized = (0.60, 0.80), |normalized| = 1.0000000
Vec2{}.normalized() = (0, 0)
```

`std::sqrt` is correctly rounded in IEEE 754 arithmetic, so `√25` is
exactly 5. The components 0.6 and 0.8 are not representable in binary, so
the normalized vector's length is 1 only to within one unit in the last
place (one *ulp*, here `2⁻²³ ≈ 1.19 × 10⁻⁷`); the program checks that
bound. Never test a normalized vector with `length() == 1.0f`.

#### Exercises

**Exercise 3.1.** A C programmer writes `struct vec2 { float x, y; };` and
`struct vec2 v; printf("%f", v.x);` inside a function. A C++ programmer
writes `Vec2 v; std::cout << v.x;`. Which program is correct, and which
property of `Vec2` changes if the `= 0.0f` initializers are removed?

<details><summary>Answer</summary>

The C program reads an indeterminate value; the C++ program prints 0.
Without the initializers `Vec2` becomes trivially default constructible,
`Vec2 v;` is indeterminate exactly as in C, and `Vec2{}` still gives zero,
because empty braces value-initialize an aggregate's members.

</details>

**Exercise 3.2.** Predict `Vec2{1e-30f, 1e-30f}.length()` and
`.normalized()`. How would you fix `length`?

<details><summary>Answer</summary>

`x * x` is `10⁻⁶⁰`, far below the smallest `float` (about `1.4 × 10⁻⁴⁵`),
so it *underflows* to 0: the length is 0 and `normalized` returns the zero
vector. `std::hypot(x, y)` scales internally and returns
`1.41421 × 10⁻³⁰` (both checked). It also fixes the opposite failure,
`x * x` overflowing for `x > 1.8 × 10¹⁹`.

</details>

### 3.1.2 Operator Overloading

C has no way to give `+` a meaning for a struct, so C vector code is a
cascade of calls: `vec2_add(pos, vec2_scale(vel, dt))`. C++ lets a
program define what the built-in operator symbols mean when at least one
operand has class or enumeration type (C++20 [over.oper]). This section
shows the course's operators, how the compiler finds them, and the rules
they cannot change.

#### Free Operators and Overload Resolution

The course defines five arithmetic operators as free functions:

```cpp
static Vec2 operator+(Vec2 a, Vec2 b) { return { a.x + b.x, a.y + b.y }; }
static Vec2 operator-(Vec2 a, Vec2 b) { return { a.x - b.x, a.y - b.y }; }
static Vec2 operator*(Vec2 v, float s) { return { v.x * s, v.y * s }; }
static Vec2 operator*(float s, Vec2 v) { return v * s; }
static Vec2& operator+=(Vec2& a, Vec2 b) { a.x += b.x; a.y += b.y; return a; }
```

When the compiler sees `a * b` with a class-type operand, C++20
[over.match.oper] collects three candidate sets: member functions
`a.operator*(b)`; non-member `operator*` functions found by ordinary lookup
and by *argument-dependent lookup* (ADL, C++20 [basic.lookup.argdep], which
searches the namespaces of the operands' types); and the built-in `*`.
Overload resolution then ranks them exactly as it ranks ordinary calls
(exact match, promotion, conversion, user-defined conversion;
[§1.3.2](01-from-c-to-cpp.md#132-overload-resolution-is-a-ranking)).
For `vel * dt` with `float dt`, `operator*(Vec2, float)` is an exact match
and wins.

Why free functions? A member `operator*` is always called on its left
operand, so `2.0f * v` would need a member of `float`, which cannot exist.
A member operator is a one-way street from the left operand; a free
operator can be entered from either end, and the overload
`operator*(float, Vec2)` handles the scalar on the left by forwarding.

Overloading cannot change an operator's *precedence*, *associativity* or
number of operands (C++20 [over.oper]), so `pos + vel * dt` multiplies
first. Nor can it invent symbols or redefine operators on built-in types
alone. The `static` keyword gives internal linkage (C++20 [basic.link]),
as in C; in a header shared by many `.cpp` files the right keyword is
`inline`, which permits identical definitions in every translation unit
(C++20 [basic.def.odr]).

**Example 3.3** (The course's demo_game_math). The program calls the
course's own demo, then checks each printed value by recomputing it.

```text
--- Example 3.3: The course's demo_game_math
pos += vel * dt      -> (11.50, 4.50)
length of (3.00, 4.00)   = 5.00
normalized           = (0.60, 0.80)
dot(facing, to_enemy) = 0.70 (> 0: enemy is in front)
cross2d(facing, to_enemy) = 0.70 (> 0: enemy is to the left)
lerp((0,0),(10,20), 0.25) = (2.50, 5.00)
clampf(15, 0, 10) = 10.00
2 * dir = (6.00, 8.00) (scalar * vector works too)
local point (1.00, 0.00) -> world (100.00, 52.00)  (scaled x2, rotated 90deg, moved to (100,50))
```

The first line is one Euler step of motion: `(10, 5) + (3, −1) × 0.5 =
(11.5, 4.5)`. The `2 * dir` line exercises the scalar-on-the-left
overload. The other lines are the subjects of the rest of this chapter.

#### Printing and Chaining

`operator<<` makes a `Vec2` printable with any output stream:

```cpp
static std::ostream& operator<<(std::ostream& os, Vec2 v)
{
    return os << "(" << v.x << ", " << v.y << ")";
}
```

It must be a free function, because the left operand is the stream, a
library type we cannot add members to. It returns the stream by reference
so that `std::cout << a << b`, which parses as `(std::cout << a) << b`,
keeps writing to the same stream (streams cannot be copied). The same
pattern explains why `operator+=` returns `Vec2&`.

Streams carry *formatting state*: `std::fixed` and `std::setprecision(2)`
stay in force until changed back, which is why `demo_game_math` restores
`std::defaultfloat` and precision 6 at its end. `std::printf` has no such
state: its format is in every call.

**Example 3.4** (operator<< and sticky stream state). The first line uses
the default format; the second inserts two vectors into an
`std::ostringstream` after setting `std::fixed` once.

```text
--- Example 3.4: operator<< and sticky stream state
(3, 4) and (0.1, 2.5)
(3.00, 4.00) (3.00, 4.00)
```

The default format shows at most six significant digits, so `0.1f`
prints as `0.1` although it stores `0.100000001490116…`. In the second
line, the second vector gets two decimals although nothing in its
insertion asked for them.

#### Value Semantics and the Cost of Passing by Value

Every course function takes `Vec2` *by value*. A `Vec2` behaves like an
`int`: assigning one copies it, and the copy is independent. That is
*value semantics*, which is what a math type should have.

By value is also the fast choice. Under the Itanium C++ ABI a class whose
copy constructor, move constructor and destructor are all trivial is passed
exactly as the C psABI passes the equivalent C struct. The System V x86-64 psABI classifies
an 8-byte struct of two `float`s as class SSE and passes it packed in the
low half of one `%xmm` register; a `Vec2` return value comes back in
`%xmm0`. Passing `const Vec2&` instead forces the caller to store the
vector to memory and pass its address in `%rdi`
([§1.2.2](01-from-c-to-cpp.md#122-references-on-the-machine) compares the
assembly). A `Mat3` is different: at 36 bytes it is class MEMORY, so a
by-value `Mat3` is copied onto the stack and a returned one is written
through a hidden pointer, which is why `Mat3::operator*` takes
`const Mat3&`. Pass small trivially copyable types by value, everything
else by `const&`; once the optimizer inlines these tiny functions, the
difference usually disappears.

| | C (`vec2_c`) | C++ (`Vec2`) |
|---|---|---|
| zero by default | no | yes, `Vec2 v;` |
| `p + v * dt` | `vec2_add(p, vec2_scale(v, dt))` | `p + v * dt` |
| layout | two `float`s | the same two `float`s |
| passing | by value in `%xmm0` | the same |
| printable | write a `print` function | `std::cout << v` |

**Example 3.5** (Value semantics and the C spelling). The program copies a
vector, modifies the copy twice with a chained `+=`, and computes the same
Euler step with C-style functions.

```cpp
Vec2 a{ 1, 2 };
Vec2 b = a;                     // an independent copy
(b += { 1, 1 }) += { 1, 1 };    // += returns Vec2&, so it chains
```

```text
--- Example 3.5: Value semantics and the C spelling
a = (1, 2), b = (3, 4)
C: (11.5, 4.5)  C++: (11.5, 4.5)  sizeof 8 vs 8
```

`a` is untouched, `b` received both additions because the first `+=`
returned a reference to `b`, and the two spellings compute identical bits.
Operator overloading is notation, not overhead.

#### Exercises

**Exercise 3.3.** `main.cpp` has no unary minus, no `-=` and no equality.
Write them, using C++20's defaulted comparison for `==`.

<details><summary>Answer</summary>

```cpp
static Vec2 operator-(Vec2 v) { return { -v.x, -v.y }; }
static Vec2& operator-=(Vec2& a, Vec2 b) { a.x -= b.x; a.y -= b.y; return a; }
// inside struct Vec2:
bool operator==(const Vec2&) const = default;   // C++20 [class.compare.default]
```

The defaulted `==` compares members with the built-in `==`, so
`-0.0f == 0.0f` holds and a NaN component makes a vector unequal to
itself. C++20 rewrites `a != b` as `!(a == b)`. For geometry, prefer a
tolerance test.

</details>

**Exercise 3.4.** Suppose `operator*(Vec2, float)` were a member,
`Vec2 operator*(float s) const`, and the free `operator*(float, Vec2)` were
deleted. Which of `v * 2.0f`, `2.0f * v` and `v * 2` compile?

<details><summary>Answer</summary>

`v * 2.0f` and `v * 2` compile: the member is a candidate because the left
operand is a `Vec2`, and `int → float` is a standard conversion. `2.0f * v`
does not: the left operand is a `float`, which has no members, there is no
non-member candidate, and the built-in `float * float` cannot accept a
`Vec2`. This is the reason the course's operators are free functions.

</details>

**Exercise 3.5.** Predict `a` after `Vec2 a{1, 2}; (a += a) += a;`.

<details><summary>Answer</summary>

`(3, 6)`, not `(4, 8)`. An overloaded operator's operands are sequenced in
the order prescribed for the built-in operator (C++20 [over.match.oper]),
and for compound assignment the right operand is sequenced before the left
(C++20 [expr.ass], a C++17 change). So the outer call first copies the
right-hand `a`, still `(1, 2)`, into its by-value parameter `b`; only then
does the inner `a += a` make `a` equal `(2, 4)`; adding the saved `(1, 2)`
gives `(3, 6)`. The program prints and checks it. Before C++17 the order
was unspecified, and code like this is best avoided anyway.

</details>

## 3.2 Products, Interpolation and Floating Point

Two products answer most geometric questions a game asks: the dot product
("in front or behind?") and the 2D cross product ("left or right?").
`lerp` blends and `clampf` limits. This sub chapter derives each and shows
where `float` arithmetic bends the textbook answer.

### 3.2.1 Dot and Cross Products

Both products are one line of code each:

```cpp
static float dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
static float cross2d(Vec2 a, Vec2 b) { return a.x * b.y - a.y * b.x; }
```

#### The Dot Product as Projection

The dot product has an algebraic definition, `a·b = aₓbₓ + a_yb_y`, and a
geometric one,

    a·b = |a| |b| cos θ,

where θ is the angle between the vectors. (Rotate both vectors so that
`a` lies on the x-axis; rotation preserves lengths and angles, and the
algebraic form becomes `|a| bₓ = |a| |b| cos θ`.) The sign says whether
the target is in front (θ < 90°), behind (θ > 90°) or exactly beside. If
`a` is a unit vector, `a·b` is the length of `b`'s *projection* onto `a`:
the shadow `b` casts on the line through `a`. A *view cone* test of
half-angle α checks `â·b̂ > cos α` (hats mark unit vectors), with no `acos`
in the per-enemy loop.

**Example 3.6** (Is the enemy in front?). The course's facing check, with
the angle and a 60° view cone added.

```text
--- Example 3.6: Is the enemy in front?
dot = 0.70, |to_enemy| = 0.9899, cos = 0.7071, angle = 45.0 deg
inside a 60 deg view cone (cos > 0.8660)? no; behind enemy: dot = -0.50
```

`(0.7, 0.7)` has length `0.7√2 = 0.9899`, so the cosine is `0.7 / 0.9899
= 1/√2` and the angle 45°: in front, but outside a 60° cone, whose
threshold is `cos 30° = √3/2 = 0.8660`. An enemy at `(−0.5, 0.2)` is
behind. The raw `dot` of 0.70 is the cosine only for unit vectors.

#### The 2D Cross Product and Orientation

In three dimensions the cross product of two vectors is a vector
perpendicular to both. Embed two plane vectors as `(aₓ, a_y, 0)` and
`(bₓ, b_y, 0)` and their cross product points along z with length

    a × b = aₓb_y − a_yb_x = |a| |b| sin θ,

where θ is now the *signed* angle from `a` to `b`, positive
counter-clockwise. That z component is `cross2d`. Its sign says which
side of `a` the vector `b` lies on, and its magnitude is the area of the
parallelogram spanned by `a` and `b`. Engines use the sign for turning
decisions and *winding* tests (is a polygon counter-clockwise?), and half
the magnitude for triangle areas.

**Example 3.7** (Left or right, and the area of a triangle).

```text
--- Example 3.7: Left or right, and the area of a triangle
cross2d: (0.7, 0.7) -> 0.70, (0.7, -0.7) -> -0.70
triangle (0,0),(4,0),(0,3): signed area 6.0 counter-clockwise, -6.0 clockwise
```

The right triangle with legs 4 and 3 has area 6, and swapping the order of
the edge vectors flips the sign: the signed area records the orientation.

#### Handedness: y-up versus y-down

"Counter-clockwise" and "left" assume that y points up, as in mathematics
and physics. Screen coordinates usually put the origin at the top-left
with y pointing *down*. Changing conventions is a reflection, `(x, y) ↦
(x, −y)`, and reflections preserve lengths and dot products but reverse
orientation, so `cross2d` changes sign. The course uses both:
[Chapter 5](05-polymorphism.md#511-inheritance-and-overriding)'s
dragon "flies up" with velocity `(0, −2)` (screen convention), while
[Chapter 11](11-collision-physics.md#1121-eulers-method-in-two-orders)'s
gravity is `(0, −9.81)` with the floor at `y = 0` (physics
convention). An engine must fix one convention internally and convert at
the boundary, usually in the renderer, or every "left" in the AI code
becomes "right" on screen.

**Example 3.8** (Flipping y flips the sign).

```text
--- Example 3.8: Flipping y flips the sign
y-up:   dot 0.70, cross2d +0.70
y-down: dot 0.70, cross2d -0.70
dragon after 1 s: (10, 8); gravity velocity after 1 s: (0, -9.81)
```

Both move towards smaller y, yet one means "up" and the other "down".

#### Exercises

**Exercise 3.6.** The player faces `(1, 0)`. What angle, in degrees, does
the direction to an enemy at `(−0.5, 0.2)` make with the facing?

<details><summary>Answer</summary>

`|e| = √(0.25 + 0.04) = 0.5385`, `cos θ = −0.5 / 0.5385 = −0.9285`, so
`θ = 158.2°`. The program checks both numbers.

</details>

**Exercise 3.7.** Using only `cross2d`, write
`bool inside(Vec2 p, Vec2 a, Vec2 b, Vec2 c)` for a triangle whose vertices
are in counter-clockwise order.

<details><summary>Answer</summary>

`p` is inside if it is on the left of (or on) every edge:

```cpp
return cross2d(b - a, p - a) >= 0 && cross2d(c - b, p - b) >= 0
    && cross2d(a - c, p - c) >= 0;
```

For the triangle of Example 3.7, `(1, 1)` is inside and `(3, 3)` is not
(checked). For a clockwise triangle use `<= 0`, or compute the winding
first from the sign of `cross2d(b − a, c − a)`.

</details>

### 3.2.2 Interpolation, Clamping and Angles

The remaining helpers are tiny, and each has a sharp edge.

#### Linear Interpolation

`lerp(a, b, t)` returns the point a fraction `t` of the way from `a` to
`b`:

```cpp
static Vec2 lerp(Vec2 a, Vec2 b, float t) { return a + (b - a) * t; }
```

It moves from `a` at `t = 0` to `b` at `t = 1` at constant speed. Games
use it for camera smoothing, fades, animation blends, and the render
interpolation of [§9.3](09-game-loop.md#93-rendering-is-sampling), which
draws an object between its last two
physics states.

The algebraically equal forms `a + (b − a)t` and `(1 − t)a + tb` differ
in floating point. The first is exact at `t = 0` and *monotonic* (larger
`t` never moves backwards) but can miss `b` at `t = 1`, because `b − a` is
rounded before it is added back. The second is exact at both ends but can
fail monotonicity. C++20's `std::lerp` (C++20 [c.math.lerp]) guarantees
both ends, monotonicity, and `lerp(a, a, t) == a`.

**Example 3.9** (Two ways to lerp). The course's quarter-way blend, then
an edge case with `a = 1`, `b = 10⁻⁸`, `t = 1`.

```text
--- Example 3.9: Two ways to lerp
lerp((0,0),(10,20),0.25) = (2.50, 5.00)
a = 1, b = 1e-8, t = 1: a + (b - a)t = 0, (1 - t)a + tb = 1e-08, std::lerp = 1e-08
```

In `float`, `10⁻⁸ − 1` rounds to exactly `−1` (floats just below 1 are
`6 × 10⁻⁸` apart), so the course's `lerp` returns `1 − 1 = 0` and misses
its endpoint completely. For a fade that must end exactly on its target,
use `std::lerp` per component or snap at `t = 1`.

#### Clamping and NaN

```cpp
static float clampf(float v, float lo, float hi)
{
    return std::max(lo, std::min(v, hi));
}
```

`clampf` keeps a value inside `[lo, hi]`: a volume in `[0, 1]`, a
circle's closest point inside a box in
[§11.1.2](11-collision-physics.md#1112-circles-and-the-closest-point). Its
edge behaviour
follows from C++20 [alg.min.max]: `std::min(a, b)` returns
`(b < a) ? b : a`, `std::max(a, b)` returns `(a < b) ? b : a`, and every
comparison with a NaN is false. So `std::min(NaN, 10)` is the NaN and
`std::max(0, NaN)` is 0: NaN is clamped to `lo`. With reversed bounds the
outer `max` always returns `lo`.

`std::clamp` (C++20 [alg.clamp]) is not a drop-in replacement. It requires
`hi < lo` to be false, so reversed bounds are undefined behaviour, and its
comparisons need a strict weak ordering, which a NaN breaks (libstdc++
happens to return the NaN). If NaN can reach a clamp, test `std::isnan`
where it enters.

**Example 3.10** (clampf at the edges).

```text
--- Example 3.10: clampf at the edges
clampf(15, 0, 10) = 10, clampf(-3, 0, 10) = 0, clampf(7.5, 0, 10) = 7.5
clampf(NaN, 0, 10) = 0, clampf(5, 10, 0) = 10
```

Turning NaN into 0 keeps a character on screen, and hides the bug that
produced the NaN.

#### Degrees, Radians and a Representable π

Trigonometric functions take radians; designers think in degrees.

```cpp
static float deg_to_rad(float degrees)
{
    constexpr float PI = 3.14159265358979f;
    return degrees * PI / 180.0f;
}
```

A `float` holds about 7 significant digits, so the literal rounds to
`3.14159274…`, *above* π. C++20's `std::numbers::pi_v<float>` (C++20
[math.constants]) is the same value and the better spelling; the `double`
`std::numbers::pi` rounds *below* π. Neither is π, so `cos(π/2)` is not
zero but the rounding error itself, since `cos(π/2 − ε) = sin ε ≈ ε`.

**Example 3.11** (Ninety degrees in float).

```text
--- Example 3.11: Ninety degrees in float
deg_to_rad(90) = 1.57079637, pi_v<float>/2 = 1.57079637, equal: yes
cos = -4.371139e-08, sin = 1.000000
```

The cosine is `−4.37 × 10⁻⁸`, the rounding error of `π/2` with its sign
reversed (negative because the `float` value overshoots). This tiny number
shows up as `−0.00` in the matrices of the next sub chapter.

#### Exercises

**Exercise 3.8.** Show that `a + (b − a)t` is exact at `t = 1` whenever
`b − a` is computed exactly, and give a condition on `a` and `b` that
guarantees this.

<details><summary>Answer</summary>

At `t = 1`, `(b − a)·1` is exact, so the result is `fl(a + fl(b − a))`.
If `fl(b − a) = b − a` exactly, the sum is `b`, which is representable, so
the rounding returns `b`. By Sterbenz's lemma `b − a` is exact whenever
`a/2 ≤ b ≤ 2a` (same sign, within a factor of two), which covers typical
interpolation between nearby positions. Example 3.9 violates it: `b` is
`10⁸` times smaller than `a`.

</details>

**Exercise 3.9.** What does `clampf(v, 10, 0)` return for every `v`,
including NaN? What does `std::clamp(v, 10.0f, 0.0f)` do?

<details><summary>Answer</summary>

`std::min(v, 0)` is some value `m`, and `std::max(10, m)` returns `m` only
if `10 < m`, which is impossible because `m ≤ 0` (or NaN). So the result is
always 10 (checked for several `v`). `std::clamp` with `hi < lo` violates
its precondition, so its behaviour is undefined.

</details>

**Exercise 3.10.** A designer rotates a sprite by 360°. How far does
`Mat3::rotation(deg_to_rad(360))` move the point `(1, 0)`?

<details><summary>Answer</summary>

`deg_to_rad(360)` is twice the `float` π, so it overshoots `2π` by about
`1.75 × 10⁻⁷`; its sine is `+1.748 × 10⁻⁷` and the point moves to
`(1.0000000, 1.748e-07)`, a distance of `1.75 × 10⁻⁷`. Invisible once, but
it accumulates if the sprite turns by 360° every frame; reduce angles
modulo 360° in degrees before converting.

</details>

## 3.3 Homogeneous Coordinates and 2D Transforms

A scene is built by moving, rotating and scaling objects. Rotation and
scale are linear, so a 2×2 matrix can hold them; translation is not. Every
engine's fix is to add a coordinate.

### 3.3.1 Making Translation Linear

A map `f` is *linear* if `f(αp + βq) = αf(p) + βf(q)`; every linear map
of the plane sends the origin to itself. Translation by `t` sends the
origin to `t`, so it is not linear. It is *affine*: a linear map followed
by a translation, `p ↦ Rp + t`, and composing affine maps by hand means
tracking `(R₂, t₂)∘(R₁, t₁) = (R₂R₁, R₂t₁ + t₂)`.

#### Affine Maps and the Plane w = 1

*Homogeneous coordinates* embed the plane into three dimensions as the
plane `w = 1`: the point `(x, y)` becomes `(x, y, 1)`. On that plane the
affine map is a 3×3 matrix:

    [ R  t ] [ p ]   [ Rp + t ]
    [ 0  1 ] [ 1 ] = [   1    ]

Every affine map is now a matrix and composition is the matrix product:
the *affine group* of the plane is represented linearly on ℝ³.

The third coordinate also separates two kinds of quantity. A *point* (a
position) carries `w = 1` and is translated. A *direction* (a velocity, a
difference of two points) carries `w = 0`, so the translation column
multiplies zero and drops out; the difference of two points has
`w = 1 − 1 = 0` automatically. It is a street address against walking
directions: "12 Main Street" changes if the town is moved, "two blocks
north" does not.

**Example 3.12** (Points and directions). `M = T(100, 50)·R(90°)` applied
to `(1, 0)` as a point and as a direction, in `double` (as in THEORY.md)
and with the course's `float` `Mat3`.

```text
--- Example 3.12: Points and directions
double: T*R maps point (1,0,1) -> (100.00, 51.00), direction (1,0,0) -> (0.00, 1.00)
float:  T*R maps point (1,0,1) -> (100.00, 51.00), direction (1,0,0) -> (-0.00, 1.00)
cos(pi/2) = 6.123e-17 in double, -4.371e-08 in float
M(P) - M(Q) = (-5.00, 2.00), M applied to P - Q as a direction = (-5.00, 2.00)
```

The direction only rotates. The `−0.00` in the `float` line is
Example 3.11's negative cosine; in `double` it is positive because
`double` π rounds down. For `P = (3, 7)`, `Q = (1, 2)`, the difference
rotated by 90° is `(−5, 2)` either way.

#### Inside Mat3: Named Constructors and Layout

```cpp
struct Mat3 {
    float m[3][3] = { {1, 0, 0}, {0, 1, 0}, {0, 0, 1} };   /* identity */

    static Mat3 translation(Vec2 t) { Mat3 r; r.m[0][2] = t.x; r.m[1][2] = t.y; return r; }
    static Mat3 rotation(float radians);   // [c -s; s c] in the top-left
    static Mat3 scale(Vec2 s);             // s.x, s.y on the diagonal
    Mat3 operator*(const Mat3& o) const;   // 27 multiply-adds
    Vec2 transform_point(Vec2 p) const;    // the matrix times (x, y, 1)
};
```

Storage is *row-major*, `m[row][col]`, and vectors are *columns*
multiplied on the right, so the translation is the last column. (OpenGL
traditionally stores column-major and Direct3D multiplies row vectors on
the left; mixing conventions between libraries is a classic bug.) The
bottom row of an affine map is `0 0 1`, so `transform_point` skips it:
six multiplications.

`translation`, `rotation` and `scale` are *named constructors*, static
member functions (C++20 [class.static]) returning a configured object.
Constructors cannot have names, and `Mat3(Vec2)` could mean translation or
scale; a named function says which at the call site. Like `Vec2`, `Mat3`
is an aggregate, and its default member initializer makes `Mat3{}` the
identity.

**Example 3.13** (Inside Mat3). The course's world matrix
`T(100, 50)·R(90°)·S(2, 2)`, printed row by row.

```text
--- Example 3.13: Inside Mat3
sizeof(Mat3) = 36, aggregate: yes, trivially copyable: yes
[   -0.00   -2.00  100.00 ]
[    2.00   -0.00   50.00 ]
[    0.00    0.00    1.00 ]
m[0][0] = -8.742e-08
```

The top-left block is `2R(90°) = [0 −2; 2 0]`, and the "zero" diagonal
entries are `2 cos(π/2)` in `float`, twice Example 3.11's cosine.

#### Exercises

**Exercise 3.11.** Using `w`, explain why the midpoint `(P + Q)/2` of two
points is a point, while `P + Q` is neither a point nor a direction.

<details><summary>Answer</summary>

`(P + Q)/2` has `w = (1 + 1)/2 = 1`: a point. Any *affine combination*
`Σαᵢ Pᵢ` with `Σαᵢ = 1` is a point independent of the origin; `lerp` is
one. `P + Q` has `w = 2`, and its value depends on where the origin is.
Combinations with `Σαᵢ = 0`, such as `P − Q`, are directions.

</details>

**Exercise 3.12.** Write `transform_dir(const Mat3&, Vec2)`. Then show
that a *surface normal* `n` must not be transformed with it when the matrix
contains a non-uniform scale, and state the correct rule.

<details><summary>Answer</summary>

`transform_dir` multiplies by the top-left 2×2 block `A` only (see
`ch03.cpp`). A normal satisfies `n·d = 0` for every tangent `d`; after the
transform the tangent is `Ad`, and `(A⁻ᵀn)·(Ad) = nᵀA⁻¹Ad = 0`, so normals
transform by the *inverse transpose* `A⁻ᵀ`. For rotations and uniform
scales this is `A` up to length; under `S(2, 1)` the normal `(1, −1)` of
`y = x` must become `(0.5, −1)`, not `(2, −1)`.

</details>

### 3.3.2 Composing Transforms

A chain of transforms is a matrix product: associative, not
commutative.

#### T·R·S: Order Matters

With column vectors, the matrix nearest the vector acts first:

    (T·R·S) p = T (R (S p)).

So the course's `T * R * S` *scales* first, then rotates, then
translates: scale the object about its own origin, orient it, then place
it. Read the product right to left, as in "shoes ∘ socks". Associativity
buys speed: compute `T·R·S` once per object per frame and apply it to
every vertex.

**Example 3.14** (T·R·S versus S·R·T). The course's demo transform, the
reverse order, and the three transforms applied one at a time.

```text
--- Example 3.14: T*R*S versus S*R*T
T*R*S: (1,0) -> (100.00, 52.00)
S*R*T: (1,0) -> (-100.00, 202.00)
one at a time, S then R then T: (100.00, 52.00)
```

`T·R·S`: scaling gives `(2, 0)`, rotating by 90° gives `(0, 2)`,
translating gives `(100, 52)`. `S·R·T` goes `(101, 50)`, `(−50, 101)`,
`(−100, 202)`: rotated and scaled about the world origin instead of its
own, the object is flung across the world.

#### Non-commutativity and the Abelian Rotations

Affine maps do not commute: `T·R ≠ R·T` in general, because `T·R`
translates by `t` while `R·T` translates by `Rt`. Rotations of the plane,
however, do commute with each other. Using the angle-addition formulas,

    R(a) R(b) = R(a + b) = R(b) R(a),

so the group of plane rotations, called SO(2) (the *special orthogonal*
group: orthogonal matrices with determinant +1), is *abelian*
(commutative), the same group as the unit circle in ℂ: `R(a) ↔ e^{ia}`.
A 2D orientation is one angle, and composing orientations adds angles.
This is what makes 2D engines simple, and it fails in 3D
([§3.4](03-game-math.md#34-rotations-in-three-dimensions)).

**Example 3.15** (Rotations commute, affine maps do not).

```text
--- Example 3.15: Rotations commute, affine maps do not
|T*R - R*T|_max = 1.00
|R(0.3)R(0.4) - R(0.7)|_max = 6.0e-08 (float), |e^0.3i e^0.4i - e^0.7i| = 1.1e-16 (double)
```

With `T = T(1, 0)` and `R = R(90°)`, `T·R` translates by `(1, 0)` and
`R·T` by `(0, 1)`. Rotations compose to within rounding.

#### Transform Hierarchies

Objects are attached to other objects: a turret to a tank, a sword to a
hand. Each stores its *local* transform relative to its *parent*, and its
*world* transform is

    world(child) = world(parent) · local(child),

applied recursively from the root of the *scene graph*. The parent's
matrix is on the left because it acts last: place the turret on the tank,
then the tank in the world. Moving the tank moves everything on it.

**Example 3.16** (A turret on a tank). The tank is at `(10, 5)` rotated
90°; the turret sits 2 units along the tank's local x-axis, rotated a
further 45°; the barrel tip is at `(1, 0)` in turret coordinates.

```cpp
const Mat3 tank = Mat3::translation({ 10, 5 }) * Mat3::rotation(deg_to_rad(90));
const Mat3 turret_local = Mat3::translation({ 2, 0 }) * Mat3::rotation(deg_to_rad(45));
const Mat3 turret_world = tank * turret_local;
```

```text
--- Example 3.16: A turret on a tank
barrel tip at (9.29, 7.71), aiming (-0.71, 0.71)
```

By hand: in tank coordinates the tip is at `(2 + cos 45°, sin 45°)`; the
tank's 90° rotation maps `(x, y)` to `(−y, x)`, giving
`(−sin 45°, 2 + cos 45°)`, and the translation adds `(10, 5)`:
`(10 − 0.7071, 7.7071)`. The barrel aims at 90° + 45° = 135°, which is
`(−0.71, 0.71)`: the rotation angles add, as Example 3.15 promised.

#### Exercises

**Exercise 3.13.** Predict where `R(90°)·T(100, 50)` sends `(1, 0)`.

<details><summary>Answer</summary>

Translate first to `(101, 50)`, then rotate by 90°, `(x, y) ↦ (−y, x)`:
`(−50, 101)`. Checked in the program.

</details>

**Exercise 3.14.** Count multiplications for transforming `N = 1000`
points by `T`, `R` and `S` one at a time with `transform_point`, against
composing `T·R·S` once and applying it.

<details><summary>Answer</summary>

`transform_point` costs 6 multiplications, so one at a time costs
`3 × 6 × 1000 = 18000`. The composed version costs two `Mat3` products of
27 multiplications each plus `6 × 1000`: `6054`. Composition wins as soon
as `N` exceeds 4 (`18N > 54 + 6N`), and an affine-aware product that skips
the constant bottom row would cut the 27 to 12.

</details>

**Exercise 3.15.** A student writes `world = local * parent_world`. For
which scenes does this still give correct pictures, and why does it fail
in general?

<details><summary>Answer</summary>

It applies the parent first and the child's local transform second,
about the world origin. That is right only when the two commute, for
example both pure translations or both pure rotations. When the parent
rotates and the child is offset, as in Example 3.16, the offset is taken
along the *world* axes instead of the parent's.

</details>

### 3.3.3 Inverting Rigid Transforms

The inverse of a transform maps world coordinates back to local ones:
for the camera, for testing a world point against an object's local
bounding box, for turning a mouse click into object coordinates.

#### The Rigid Inverse

A *rigid* transform is a rotation followed by a translation, `p ↦ Rp + t`:
it preserves distances and angles. To invert it, solve `p′ = Rp + t` for
`p`: subtract `t`, then undo `R`. Rotation matrices are *orthogonal*,
meaning `RᵀR = I`, so `R⁻¹ = Rᵀ` and

    p = Rᵀ(p′ − t) = Rᵀp′ − Rᵀt,

which in homogeneous form is

    [ R  t ]⁻¹   [ Rᵀ  −Rᵀt ]
    [ 0  1 ]   = [ 0     1  ].

No determinant and no division: a transpose and a matrix-vector product,
exact up to rounding.

```cpp
static Mat3 rigid_inverse(const Mat3& a)
{
    Mat3 r;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) r.m[i][j] = a.m[j][i];      // R^T
    r.m[0][2] = -(r.m[0][0] * a.m[0][2] + r.m[0][1] * a.m[1][2]); // -R^T t
    r.m[1][2] = -(r.m[1][0] * a.m[0][2] + r.m[1][1] * a.m[1][2]);
    return r;
}
```

**Example 3.17** (M times its rigid inverse). For `M = T(100, 50)·R(90°)`
in `double` and in `float`, and for 1000 random rigid transforms with
translations up to 100.

```text
--- Example 3.17: M times its rigid inverse
|M * rigid_inverse(M) - I|_max = 0.00e+00 (double), 0.00e+00 (float)
1000 random rigid transforms (double): worst 2.84e-14
```

For this `M` the product is the identity to the last bit. For random
transforms the worst residual is about one `double` rounding error at the
size of the translation, `100 × 2.2 × 10⁻¹⁶ ≈ 2 × 10⁻¹⁴`: the error scales
with the size of the numbers, as floating-point error always does.

#### The Camera as an Inverse

A camera has a world transform `C` like any object. To draw from its
point of view, the renderer needs positions *relative to the camera*,
`C⁻¹` applied to world coordinates: the *view matrix*, which for a rigid
camera is `rigid_inverse(C)`. Instead of moving the camera through the
set, the renderer moves the whole set the opposite way in front of a fixed
camera.

**Example 3.18** (World to view). A camera at `(100, 50)`, rotated 90° so
that its local x-axis points along world +y.

```text
--- Example 3.18: World to view
camera at (100,50) facing +y: world (100,51) -> view (1.00, 0.00), world (90,50) -> view (0.00, 10.00)
```

One unit above the camera is one unit straight ahead. The point with
`p′ − t = (−10, 0)` becomes `Rᵀ(−10, 0) = (0, 10)`, 10 units to the
camera's left; mapping back with `C` confirms the round trip.

#### When the Shortcut Fails: Scale

The rigid inverse assumes `R` is orthogonal. If the matrix contains a
scale, the block is `A = RS`, `Aᵀ` is not `A⁻¹`, and the function
silently returns a wrong matrix.

**Example 3.19** (The shortcut needs an orthogonal R). `M = T(5, 0)·R(90°)
·S(2, 2)`, inverted by `rigid_inverse` and by a general `affine_inverse`
that inverts the 2×2 block through its determinant.

```text
--- Example 3.19: The shortcut needs an orthogonal R
with scale 2: rigid_inverse residual 15.00, affine_inverse residual 0.0e+00
M * rigid_inverse(M): diagonal 4.00 4.00, translation (-15.00, 0.00)
```

With `A = 2R`, the "inverse" block is `Aᵀ = 2Rᵀ`, so `AAᵀ = 4I` instead
of `I` (diagonal 4), and the translation becomes `−4t + t = −3t =
(−15, 0)`, the largest error. The general inverse divides by
`det A = 4` and is correct. Engines keep scale out of cameras for this
reason, and store object transforms as separate translation, rotation and
scale so the inverse can be built from the parts.

#### Exercises

**Exercise 3.16.** Derive `[R t; 0 1]⁻¹` by multiplying out
`[R t; 0 1]·[X y; 0 1] = I`, and show why it needs no division.

<details><summary>Answer</summary>

The product is `[RX  Ry + t; 0 1]`. Setting it to `I` gives `RX = I` and
`Ry + t = 0`. Since `R` is orthogonal, `X = R⁻¹ = Rᵀ`, and
`y = −R⁻¹t = −Rᵀt`. Transposing and multiplying use only additions and
multiplications; the division that a general inverse needs (by the
determinant) is replaced by the knowledge that `R⁻¹ = Rᵀ`.

</details>

**Exercise 3.17.** Extend the shortcut to `M = T·R·S(s, s)` with a uniform
scale `s ≠ 0`.

<details><summary>Answer</summary>

The block is `A = sR`, so `A⁻¹ = Rᵀ/s = Aᵀ/s²`. Hence
`M⁻¹ = [Aᵀ/s²  −Aᵀt/s²; 0 1]`: take `rigid_inverse(M)` and divide its top
two rows by `s²`. The program does this for `s = 2` and checks
`M·M⁻¹ = I` to `10⁻⁶`. A non-uniform scale needs the general inverse.

</details>

## 3.4 Rotations in Three Dimensions

The course's engine is 2D, but every engine that grows a third dimension
meets the same problem: a 3D orientation is not a number. Rotations in
space do not commute, three angles cannot describe them smoothly, and the
unit quaternion that engines settle on carries a sign that vectors cannot
see: it is the spin-1/2 rotation group SU(2) of physics.

### 3.4.1 From Euler Angles to Quaternions

The rotations of space form SO(3): 3×3 orthogonal matrices with
determinant +1, nine numbers with three degrees of freedom (an axis and an
angle). The question is which numbers to store.

#### Three Angles and a Singularity

The obvious choice is three *Euler angles*: yaw about z, pitch about y,
roll about x, composed as
`E(yaw, pitch, roll) = R_z(yaw)·R_y(pitch)·R_x(roll)`. Each angle has a meaning, but at pitch 90° the yaw and roll
axes line up and the product depends only on `roll − yaw`: row 0 of
`E(a, 90°, b)` is `(0, sin(b − a), cos(b − a))`. One degree of freedom
has vanished. This is *gimbal lock*, named after mechanical gyroscope
gimbals, where two rings that line up really do lose an axis.

**Example 3.20** (Two Euler triples, one rotation).

```text
--- Example 3.20: Two Euler triples, one rotation
pitch 90: |E(30,90,10) - E(50,90,30)|_max = 1.1e-16
pitch  0: |E(30, 0,10) - E(50, 0,30)|_max = 0.326
```

At pitch 90° both triples have `roll − yaw = −20°` and are the same
rotation, so near there a small change of rotation can need a large jump
in the angles, and interpolated angles spin wildly. At pitch 0° the
triples differ by 0.326 in some entry. Every choice of three Euler axes
has such a singularity somewhere.

#### Why No Three-Number Fix Exists

No cleverer set of three numbers exists: Stuelpnagel (1964) proved that
no three-parameter representation of SO(3) is both global and free of
singularities. Topology says why. Store a rotation as a *rotation vector*,
an axis `n̂` scaled by the angle θ ∈ [0, π]; these fill a ball of radius
π. A rotation by π about `n̂` equals one about `−n̂`, so opposite points of
the ball's surface must be glued together, which makes the *real
projective space* ℝP³: SO(3), topologically. No smooth three-number chart
covers it without a seam, just as no flat map of the Earth avoids tearing
it. Four numbers do: the 3-sphere S³ (unit vectors of ℝ⁴) covers every
rotation smoothly, each one twice. Those four numbers are a unit
quaternion.

**Example 3.21** (Hamilton's rules). A *quaternion* `q = w + xi + yj + zk`
has a real part `w` and a vector part `(x, y, z)`, and multiplies by
Hamilton's rules `i² = j² = k² = ijk = −1`, which imply `ij = k`,
`ji = −k` and their cyclic versions:

```cpp
Quat operator*(Quat a, Quat b) // Hamilton product
{
    return { a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
             a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
             a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
             a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w };
}
```

```text
--- Example 3.21: Hamilton's rules
i*i = -1, j*j = -1, k*k = -1, i*j*k = -1 (real parts; vector parts 0)
i*j = +1k, j*i = -1k
1000 random pairs: | |pq| / (|p||q|) - 1 | <= 4.4e-16
```

The rules hold exactly, and `|pq| = |p||q|`, so unit quaternions form a
group.

#### Rotating a Vector by Conjugation

The unit quaternion for a rotation by angle θ about a unit axis `n̂` is

    q = (cos θ/2, n̂ sin θ/2).

Note the *half* angle. A vector `v` is rotated by treating it as the pure
quaternion `(0, v)` and *conjugating*:

    v′ = q v q*,   q* = (w, −x, −y, −z).

Rotating by `a` and then by `b` is the quaternion `ba`, read right to
left like matrices. The half angle is needed because `q` multiplies `v`
twice, once on each side, and each factor contributes half the turn.

**Example 3.22** (Rotation by conjugation). A quarter turn about z, then
the composition test of THEORY.md over 1000 random pairs.

```text
--- Example 3.22: Rotation by conjugation
q = (0.7071, 0, 0, 0.7071) rotates (1,0,0) to (0.000, 1.000, 0.000)
1000 random pairs: |R(ba)v - R(b)R(a)v| <= 1.78e-15
```

`cos 45° = sin 45° = 0.7071`. The random pairs use THEORY.md's loop,
`axis_angle({ g(rng), g(rng), g(rng) }, g(rng) * 2)`, which hides a C++
lesson: the draws inside the braces happen in order (C++20
[dcl.init.list]), but the two function arguments are *indeterminately
sequenced* (C++20 [expr.call]), so another compiler may draw the angle
first and print different numbers. Portable code draws into named
variables first. (The `std::normal_distribution` algorithm is also
implementation-specific, unlike `std::mt19937`.)

#### Exercises

**Exercise 3.18.** For `E(a, −90°, b)`, which combination of yaw `a` and
roll `b` survives?

<details><summary>Answer</summary>

`a + b`. With `R_y(−90°)` the sign of the coupling flips: the matrix
depends on `sin(a + b)` and `cos(a + b)`. The program checks that
`E(30°, −90°, 10°) = E(20°, −90°, 20°)`, and that `E(30°, −90°, 10°)` and
`E(50°, −90°, 30°)` differ.

</details>

**Exercise 3.19.** Rotating with `q v q*` takes two Hamilton products. Is
that the cheapest way to rotate many vectors by the same `q`?

<details><summary>Answer</summary>

No. Two general products cost `2 × 16 = 32` multiplications. Converting
`q` once to a 3×3 matrix (a dozen or so) and then using 9 per vector wins
for more than a couple of vectors, which is why renderers upload
matrices, not quaternions.

</details>

### 3.4.2 The Double Cover and SU(2)

Every rotation has two unit quaternions, `q` and `−q`, because `q v q*`
contains `q` twice and the signs cancel. The map S³ → SO(3) is *2-to-1*, a
*double cover*, and the sign is visible to any code that compares or
interpolates quaternions.

#### Unit Quaternions Are SU(2)

SU(2) is the group of 2×2 complex unitary matrices (`UU^H = I`, where `^H`
is the conjugate transpose) with determinant 1. With the Pauli matrices
`σx = [0 1; 1 0]`, `σy = [0 −i; i 0]`, `σz = [1 0; 0 −1]`, the map

    w + x i + y j + z k   ↦   U = w·I − i (x σx + y σy + z σz)
                            = [ w − iz    −y − ix ]
                              [ y − ix     w + iz ]

is a group isomorphism from unit quaternions to SU(2): it respects
products, `U(ab) = U(a)U(b)`, and every image has `det U = w² + x² + y² +
z² = 1` and is unitary. Quaternion `i` goes to `−iσx`, and the check
`(−iσx)(−iσy) = −σxσy = −iσz` is Hamilton's `ij = k`. For a rotation,
`U(q) = cos(θ/2) I − i sin(θ/2) n̂·σ = e^{−iθ n̂·σ/2}`, which is exactly the
spin-1/2 rotation operator of quantum mechanics (Sakurai and Napolitano,
2011). The half angle that made conjugation work is the same half angle
that makes an electron's spin a spin-1/2.

**Example 3.23** (Unit quaternions are SU(2)). `U(k)`, then the
homomorphism, determinant and unitarity tests over the same 1000 random
pairs.

```cpp
M2 su2(Quat q)                        // w I - i (x sx + y sy + z sz)
{
    const C i(0, 1);
    return { C(q.w) - i * q.z, -C(q.y) - i * q.x, C(q.y) - i * q.x, C(q.w) + i * q.z };
}
```

```text
--- Example 3.23: Unit quaternions are SU(2)
U(k) = [ -1i  0 ; 0  +1i ]
1000 random pairs: |U(ab) - U(a)U(b)| <= 2.48e-16, |det U - 1| <= 4.44e-16, |U U^H - I| <= 4.44e-16
```

`U(k) = −iσz`, and every identity holds to a couple of rounding
errors.

#### Turning by 2π and 4π

Put θ = 2π into `q = (cos θ/2, n̂ sin θ/2)`: `q = (cos π, 0) = −1`. A full
turn, which leaves every vector where it was, is the quaternion −1, not
+1. Only a turn by 4π returns to `q = +1`. In physics, a spinor (a
spin-1/2 state) changes sign under a 2π rotation while vectors, which
transform by the *adjoint* action `q v q*` (spin 1), come back unchanged.
Dirac's *belt trick* makes this visible: hold one end of a belt fixed and
rotate the buckle by 2π, and the belt stays twisted; rotate by 4π, and the
twist can be undone without turning the buckle.

**Example 3.24** (Turning by 2π and 4π).

```text
--- Example 3.24: Turning by 2pi and 4pi
rotate by 2pi about z: q = (-1.000, 0.000k), vector moved by 6.28e-16; by 4pi: q = (1.000, -0.000k)
```

The vector moves by a rounding error while its quaternion is −1. The
`−0.000` is `sin(2π)` in `double`, a tiny negative number.

#### Commuting Rotations, Anticommuting Spinors

A rotation by π about x and a rotation by π about y commute as rotations:
`R_x(π) = diag(1, −1, −1)` and `R_y(π) = diag(−1, 1, −1)` are diagonal,
and both products are `diag(−1, −1, 1) = R_z(π)`. Their quaternions are
`i` and `j`, and `ij = k` while `ji = −k`: the quaternions *anticommute*.
Both `k` and `−k` represent `R_z(π)`, so vectors cannot tell, but the
sign is real data in the quaternion.

**Example 3.25** (Commuting rotations, anticommuting spinors).

```text
--- Example 3.25: Commuting rotations, anticommuting spinors
R_y(pi)R_x(pi) = -1.000k, R_x(pi)R_y(pi) = 1.000k: same SO(3) rotation, spinors differ by a sign
both send (1,2,3) to (-1.000, -2.000, 3.000)
```

The vector result is a rotation by π about z, `(x, y, z) ↦ (−x, −y, z)`,
for both orders.

#### Antipodal Quaternions, One Rotation

The double cover is the glue of
[§3.4.1](03-game-math.md#341-from-euler-angles-to-quaternions): `q` and
`−q` are antipodes of S³, and identifying them turns S³ into ℝP³ = SO(3).
Formally, `q ↦ (v ↦ q v q*)` maps SU(2) onto SO(3) with kernel {±1}, so
SO(3) ≅ SU(2)/ℤ₂. Concretely, θ about `n̂` and `2π − θ` about `−n̂` are
the same rotation with opposite quaternions.

**Example 3.26** (Antipodal quaternions, one rotation). The axis
`n̂ = (1, 2, 2)/3`, angle 1 rad, against axis `−n̂` and angle `2π − 1`;
then π about `n̂` against π about `−n̂`.

```text
--- Example 3.26: Antipodal quaternions, one rotation
q(n, 1) = (0.8776, 0.1598, 0.3196, 0.3196)
q(-n, 2pi - 1) = (-0.8776, -0.1598, -0.3196, -0.3196)
|q + q'| = 1.4e-16, rotated vectors differ by 5.0e-16; pi about n and -n: 5.1e-16
```

`cos 0.5 = 0.8776` and `sin 0.5 / 3 = 0.1598`; the second quaternion is
the exact negative of the first, and both rotate a test vector
identically.

#### Exercises

**Exercise 3.20.** Show that `q ↦ (v ↦ q v q*)` has kernel {±1}, and
conclude that SO(3) ≅ SU(2)/ℤ₂.

<details><summary>Answer</summary>

If `q v q* = v` for every pure `v`, then `qv = vq` for all `v` (multiply on
the right by `q`, using `q*q = 1`). A quaternion commuting with `i`, `j`
and `k` has zero vector part (`qi = iq` kills the `y` and `z` parts, `qj =
jq` the `x` part), so `q` is real, and unit norm gives `q = ±1`. The map is
onto SO(3) (every rotation has an axis and angle), so by the first
isomorphism theorem SO(3) ≅ SU(2)/{±1}.

</details>

**Exercise 3.21.** In 2D, Spin(2) is again a circle double-covering SO(2),
via `z ↦ z²`. Why does no 2D engine bother with it, while every 3D engine
uses the 3D double cover?

<details><summary>Answer</summary>

SO(2) is already a circle: one angle, or one unit complex number acting by
`v ↦ zv`, parametrizes it globally without singularities, and it is
abelian. SO(3) has no singularity-free 3-parameter chart and fundamental
group ℤ₂; S³ = SU(2) is its simply connected cover and the smallest smooth
global parametrization.

</details>

**Exercise 3.22.** Compute `U(i)` and verify `U(i)² = −I`.

<details><summary>Answer</summary>

With `w = y = z = 0`, `x = 1`: `U = [0 −i; −i 0] = −iσx`. Then
`U² = (−i)²σx² = −I`, matching `i² = −1`. The program checks both
entries and the square exactly.

</details>

### 3.4.3 Interpolating Rotations

Animation blends between orientations, and with quaternions the natural
path between two of them is an arc on S³.

#### slerp and nlerp

*Spherical linear interpolation* (slerp, Shoemake, 1985) follows the great
circle from `q₀` to `q₁`, the shortest path on the sphere (a *geodesic*),
at constant angular velocity. If `cos Ω = q₀·q₁` (the 4D dot product),

    slerp(q₀, q₁, t) = [sin((1 − t)Ω) q₀ + sin(tΩ) q₁] / sin Ω.

The cheaper *normalized lerp* (nlerp) interpolates linearly in ℝ⁴ and
normalizes: `(1 − t)q₀ + tq₁`, divided by its length. Projecting the chord
onto the sphere stays on the same great circle, so nlerp follows the same
path, but not at the same speed: equal steps along the chord become
unequal arcs, longest in the middle. Starting from the identity, nlerp's
rotation angle at `t` is `2 atan[t sin Ω / (1 − t + t cos Ω)]`.

Picture a bead sliding at constant speed along a chord of a wheel, with
its shadow cast onto the rim from the hub: the shadow races near the
middle of the chord, which is closest to the hub.

**Example 3.27** (slerp against nlerp). A 2.5 rad rotation about y in 10
equal steps of `t`, measuring each step's rotation angle.

```text
--- Example 3.27: slerp against nlerp
2.5 rad in 10 steps: slerp step 0.2500..0.2500 rad, nlerp step 0.2030..0.2866 rad
nlerp fastest / slowest = 1.41
```

Every slerp step is a tenth of 2.5 rad; nlerp's run from 0.2030 at the
ends to 0.2866 in the middle, a ratio of 1.41 (checked against the closed
form). Animation blending between nearby poses usually accepts nlerp; a
camera sweeping a large angle at a scripted speed usually cannot.

#### The Short Way Round

Because `q` and `−q` are the same rotation, two orientations have two
quaternion paths between them: the short arc, and the long one through
the antipode. If `q₀·q₁ < 0` the two are on opposite hemispheres and slerp
as written takes the long arc, turning by `2π − θ` instead of θ. The fix
is to negate one endpoint first, which changes no rotation:

```cpp
double c = qdot(a, b);
if (c < 0) { b = neg(b); c = -c; }        // shortest arc: q ~ -q
if (c > 0.9995) return nlerp(a, b, t);   // nearly equal: avoid 0/0
```

The second guard matters as much. When `q₀ ≈ q₁`, the formula divides
by `sin Ω ≈ 0`, and when `q₀·q₁` rounds to 1 it computes `0/0`, which
C++20 [expr.mul] makes undefined behaviour even for floating point (IEEE
754 hardware gives NaN). The first version of THEORY.md's `slerp` lacked
this guard, harmlessly only because its endpoints were never equal;
`theory_examples.cpp` now has the same fallback.

**Example 3.28** (The short way round). From the identity to `−q`, where
`q` is a 0.5 rad rotation about y, summing 100 step angles.

```text
--- Example 3.28: The short way round
a.b = -0.9689; rotation swept with the flip 0.5000 rad, without it 5.7832 rad
```

Without the flip the object turns `2π − 0.5 = 5.7832` rad, nearly a full
turn the wrong way, to reach an orientation 0.5 rad away.

#### Keeping Quaternions on the Sphere

Every product rounds, so a game updating `q = q * dq` each frame walks
off the unit sphere, and a non-unit `q` also scales: `q v q*` multiplies
lengths by `|q|²`. Each product adds a relative error of order the
*unit roundoff* `u = 2⁻²⁴ ≈ 6 × 10⁻⁸` in `float`. If those errors were independent with
random signs, the drift after `N` products would grow like `√N u`; if they
are biased, like `N u`.

**Example 3.29** (Drift off the unit sphere in float). One million
products by a fixed 0.01 rad rotation about `(1, 2, 3)`, without and with
renormalization after every product.

```text
--- Example 3.29: Drift off the unit sphere in float
after 1000000 products: | |q| - 1 | = 1.69e-02 (max 1.69e-02); renormalized every step: max 1.24e-07
unit roundoff u = 5.96e-08; sqrt(N) u = 5.96e-05, N u = 5.96e-02
```

The drift reaches `1.69 × 10⁻²`, about 280 times the random-walk
estimate and 0.28 of the worst-case linear bound: the errors of a repeated
identical product are biased, not random, and the maximum equals the final
value because the drift only grows. After 10⁶ frames (about 4.6 hours at
60 Hz) the rotation would also scale every vector by `|q|²`, a 3.4%
error. Renormalizing, one square root and four divisions, keeps the error
at about `2u`; engines do it every frame, or at least every few hundred
compositions.

#### Exercises

**Exercise 3.23.** Estimate the drift per multiply and decide how often an
engine must renormalize to keep `||q| − 1|` below `10⁻⁵`.

<details><summary>Answer</summary>

Each product adds a relative error of order `u ≈ 6 × 10⁻⁸`;
Example 3.29 measured `1.69 × 10⁻⁸` per product (biased). The worst case
`N u < 10⁻⁵` gives `N < 167`, the measured rate about 600. Renormalizing
every frame is cheap and removes the question.

</details>

**Exercise 3.24.** Find the bug: an animation system calls
`slerp(q, q, 0.5)` with the first version of THEORY.md's `slerp`, which
had the shortest-arc flip but no small-angle guard.

<details><summary>Answer</summary>

`c = q·q` rounds to 1, `Ω = acos(1) = 0`, and both weights are
`sin(0)/sin(0) = 0/0`. In C++ that division is undefined behaviour (C++20 [expr.mul]); on
IEEE hardware it yields NaN, and the NaN orientation propagates into every
transform that uses it. Fall back to nlerp (or return `q₀`) when `c` is
close to 1, as `ch03.cpp` and now `theory_examples.cpp` do for
`c > 0.9995`.

</details>

**Exercise 3.25.** For Example 3.27's rotation (`Ω = 1.25`), at what `t`
is nlerp's angular speed greatest, and how does it compare with slerp's?

<details><summary>Answer</summary>

By symmetry at `t = 1/2`. Differentiating `2 atan[t sin Ω / (1 − t +
t cos Ω)]` gives `4 tan(Ω/2) = 2.8859` rad per unit `t` there and
`2 sin Ω = 1.8980` at the ends, against slerp's constant `2Ω = 2.5`. The
program finds the peak at `t = 0.500`. The step ratio of Example 3.27,
1.41, is below the speed ratio 1.52 because each step averages the speed
over a tenth of the path.

</details>

## Further reading

- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- K. Shoemake, *Animating Rotation with Quaternion Curves*, Computer
  Graphics (Proceedings of SIGGRAPH), 1985.
- J. Stuelpnagel, *On the Parametrization of the Three-Dimensional
  Rotation Group*, SIAM Review, 1964.
- J. B. Kuipers, *Quaternions and Rotation Sequences*, Princeton
  University Press, 1999.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 2nd ed.,
  Addison-Wesley, 2011.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
