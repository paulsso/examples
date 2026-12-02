# C++ Game Engine Course — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what every function in
`main.cpp` does and why an engine needs it. This companion explains **why it
works and where it breaks**: the linear algebra under the transforms (with
quaternions and their SU(2) double cover as the 3D extension), what a
virtual call costs at the instruction level, the memory hierarchy measured
rather than asserted, the fixed-timestep loop as a sampling problem, the
stability theory of the integrator, and the convex geometry behind
collision detection.

Every worked example lives in [`theory_examples.cpp`](theory_examples.cpp),
which asserts its own results and exits nonzero on any failure. Chapter 5
also compiles [`theory_devirt.cpp`](theory_devirt.cpp) to assembly and
asserts on the instructions. Run it with:

```bash
make theory   # -O2 build + ASan/UBSan build (reduced sizes), both self-checking
```

The outputs below are pasted from a real `make theory` run (g++ 13.3,
x86-64 Linux, a 4-core Xeon at 2.1 GHz whose `lscpu` reports 48 KiB L1d and
2 MiB L2 per core and a 260 MiB shared L3). Timings vary between runs and
machines; counts, exponents, eigenvalues and instruction sequences do not.
The examples file is C++20 (concepts) and compiles warning-free under the
course's `-Wall -Wextra -pedantic`.

## Table of Contents

1. [From C to C++ — overload ranking, references in the ABI](#1-from-c-to-c)
2. [Classes & RAII — construction order and partial construction](#2-classes--raii)
3. [Game Math — homogeneous coordinates, quaternions, SU(2)](#3-game-math)
4. [Templates & the STL — concepts and subsumption](#4-templates--the-stl)
5. [Polymorphism — vtable layout and devirtualization](#5-polymorphism--virtual-dispatch)
6. [Move Semantics — value categories and elision](#6-move-semantics--smart-pointers)
7. [Memory & Performance — the cache hierarchy, measured](#7-memory--performance)
8. [Entity Component System — archetypes](#8-entity-component-system)
9. [Game Loop & Timing — the accumulator as a sampler](#9-game-loop--timing)
10. [Events & Input — the observer, lifetimes and feedback](#10-events--input)
11. [Collision & Physics — symplectic integration, SAT, GJK](#11-collision--physics)
12. [Renderer Abstraction — interfaces, decorators, rasterization](#12-renderer-abstraction)
13. [Pathfinding & AI — A* as reweighted Dijkstra; hysteresis](#13-pathfinding--ai)
14. [Concurrency — false sharing, Amdahl, bandwidth ceilings](#14-concurrency-a-job-system)
15. [Mini Game — determinism and replays](#15-mini-game)
16. [Further reading](#further-reading)

---

## 1. From C to C++

### Theory

**Overload resolution is a ranking, not a search for "the closest type".**
For each argument the compiler builds an *implicit conversion sequence* and
ranks it: exact match (including lvalue-to-rvalue and qualification
adjustments) > promotion (`char`/`short` → `int`, `float` → `double`) >
conversion (`double` → `float`, `double` → `int`, derived → base) >
user-defined conversion (`const char*` → `std::string`). A candidate wins
only if it is at least as good for every argument and strictly better for
one. Consequence for the course's `describe(int)` / `describe(float)`:
`describe(2.5)` is **ambiguous**, because `double → float` and
`double → int` are both "conversion" rank; that is why `main.cpp` writes
`3.5f`.

**References are aliases in the language and pointers in the ABI.** A
reference cannot be null or reseated, which is a contract for the reader,
but `struct { int& r; }` is pointer-sized and an `int&` parameter is passed
as an address. The performance-relevant corollary is the reverse one: under
the SysV x86-64 ABI a small trivially copyable struct such as `Vec2` (two
`float`s) is passed *by value in one SSE register*, while `const Vec2&`
forces it into memory. The course's math functions take `Vec2` by value,
which is the right call; `const&` is for types that are large or not
trivially copyable (`std::string`).

### Worked example

```cpp
IntTag pick(int);  FloatTag pick(float);  StrTag pick(const std::string&);
template <typename T> concept Pickable = requires(T t) { pick(t); };

static_assert(std::is_same_v<decltype(pick('a')), IntTag>, "promotion beats conversion");
static_assert(!Pickable<double>, "double->int and double->float tie: ambiguous");
static_assert(std::is_same_v<decltype(pick("goblin")), StrTag>, "user-defined conversion");
static_assert(sizeof(HoldsRef) == sizeof(int*), "a reference member is a pointer underneath");
```

```text
== Chapter 1: overload ranking and references ==
    pick('a') -> int (promotion); pick(2.5f) -> float (exact);
    pick(2.5) -> ambiguous (two conversions tie); all static_assert'ed
    sizeof(struct{int&}) = 8 = sizeof(int*)
```

A concept can test *whether an expression is well-formed*, which turns
"this call is ambiguous" into a compile-time boolean.

### Exercises

1. Add `describe(double)`. Which calls change meaning? Which existing call
   site would now be ambiguous, if any?
2. Which overload does `pick(nullptr)` select under `-std=c++20`, why is
   that a latent crash, and what changed in C++23?
3. Write a function taking `Vec2` by value and one taking `const Vec2&`;
   compare the assembly at `-O2` for a non-inlined call.

<details><summary>Hints</summary>

1. `describe(2.5)` becomes an exact match; `describe(3.5f)` stays `float`
   (exact beats promotion to `double`). Nothing becomes ambiguous.
2. `StrTag`: `nullptr_t` has no conversion to `int` or `float`, but a
   null-pointer conversion to `const char*` followed by the user-defined
   `std::string(const char*)` is a valid sequence, so it compiles and calls
   `strlen(nullptr)` at run time. C++23 adds a deleted
   `basic_string(nullptr_t)`, turning it into a compile error (checked with
   g++ 13 in both modes).
3. By value: `movq %xmm0` straight into the callee. By reference: the
   caller spills to the stack and passes `%rdi`.

</details>

### Test sketch

```cpp
static_assert(!Pickable<double>);           // overload-set design tests live at compile time
static_assert(std::is_trivially_copyable_v<Vec2> && sizeof(Vec2) == 8);   // pass-by-value is cheap
```

---

## 2. Classes & RAII

### Theory

**Members are constructed in declaration order**, whatever order the
member-initializer list is written in (`-Wreorder` warns about the
mismatch), and destroyed in exactly the reverse order. If the k-th member's
constructor throws, members 1 … k−1 are destroyed and the object's own
destructor is *not* called, because the object never began its lifetime.
RAII members therefore make a class exception-safe by construction; a class
holding two raw resources does not.

**Engine-specific wrinkle: the GPU is asynchronous.** A real
`TextureHandle` destructor cannot free GPU memory immediately: frames still
in flight may sample it. Production engines push the handle onto a
*deferred-deletion queue* tagged with the current frame's fence, and free it
when the GPU signals that fence. RAII still owns the *decision*; the
release is scheduled rather than immediate.

### Worked example

```cpp
struct Sprite {
    Res texture{ "tex" };
    Res sound{ "snd" };
    Res shader;
    explicit Sprite(bool fail_shader) : shader("shd", fail_shader) {}
};
```

```text
== Chapter 2: member order and partial construction ==
    full lifetime : +tex +snd +shd -shd -snd -tex 
    shader throws : +tex +snd -snd -tex (no -shd: it never existed)
```

### Exercises

1. Reorder the initializer list to `shader(...), texture(...), sound(...)`.
   What changes in the log, and what does the compiler say?
2. Sketch a `DeferredDeleter` that frees GPU handles N frames later.
   Which RAII type owns what?

<details><summary>Hints</summary>

1. Nothing changes at run time; `-Wreorder` warns that the list does not
   match declaration order.
2. The handle's destructor moves the raw id into the deleter's ring buffer
   slot `frame % N`; the deleter (itself RAII, owned by the renderer)
   frees slot `k` when fence `k` completes and drains everything in its
   destructor after a full GPU wait.

</details>

### Test sketch

```cpp
TEST(Raii, PartialConstructionCleansUp) {
    log.clear();
    ASSERT_THROW(Sprite(true), std::runtime_error);
    ASSERT_EQ(log, (Log{"+tex", "+snd", "-snd", "-tex"}));
}
```

---

## 3. Game Math

### Theory

**Homogeneous coordinates make the affine group linear.** An affine map
`p ↦ Rp + t` is not linear on ℝ², but on the plane `w = 1` of ℝ³ it is the
matrix `[R t; 0 1]`. Points carry `w = 1` and are translated; directions
(differences of points) carry `w = 0` and are not. Composition is matrix
multiplication, so a transform hierarchy is a product along the scene
graph. Two identities every engine uses:

- **Rigid inverse.** For orthogonal `R`, `[R t; 0 1]⁻¹ = [Rᵀ −Rᵀt; 0 1]`:
  no general inversion, no division, and exact up to rounding. The camera
  (view) matrix is this inverse of the camera's world transform.
- **Order.** `T·R·S` applied to a column vector scales first. Affine maps
  do not commute (`T·R ≠ R·T`), while 2D rotations do: SO(2) is abelian and
  isomorphic to the unit circle in ℂ, `R(a)R(b) = R(a+b)`.

**3D rotations: from SO(3) to quaternions.** SO(3) has no global
three-parameter chart without singularities (topologically it is ℝP³), so
any Euler-angle scheme has a gimbal-lock singularity somewhere. Unit
quaternions `q = (cos θ/2, n̂ sin θ/2)` parametrize rotations by points on
the 3-sphere S³ with no singularity. A vector rotates by conjugation,
`v′ = q v q*`, which is a bilinear (adjoint) action, so `q` and `−q`
produce the same rotation: the map S³ → SO(3) is **2-to-1**.

**This is spin-1/2.** The unit quaternions *are* SU(2). With the Pauli
matrices,

```text
w + x i + y j + z k   ↦   U = w·I − i (x σx + y σy + z σz)
                        = [ w − iz    −y − ix ]
                          [ y − ix     w + iz ]
```

is an isomorphism of groups (`U(ab) = U(a)U(b)`, `det U = 1`, `U` unitary).
The half-angle in `q` is the `e^{−iθ n̂·σ/2}` of a spin-1/2 rotation
operator, and the consequences are the familiar ones:

- A rotation by 2π gives `q = −1`: a spinor changes sign, while vectors
  (`q v q*`, the spin-1 / adjoint representation) come back unchanged. A
  rotation by 4π gives `q = +1` (Dirac's belt trick).
- Rotations by π about x and about y commute in SO(3) (both products are
  rotation by π about z), but their quaternions *anticommute*:
  `ij = k`, `ji = −k`. The sign is invisible to vectors and visible to
  spinors.
- For interpolation the sign matters: `q` and `−q` are antipodal on S³, so
  `slerp` must flip one endpoint when `q₀·q₁ < 0` to take the short arc.

**Interpolation on S³.** `slerp` follows the great circle (a geodesic of
S³) at constant angular velocity. `nlerp` (lerp, then normalize) follows the
chord's projection: cheaper, also on the geodesic, but its angular velocity
peaks mid-way. For a 2.5 rad rotation the ratio of fastest to slowest step
is 0.2866 / 0.2030 ≈ 1.41 (measured below). Animation blending often
accepts nlerp; camera paths usually cannot.

**Handedness note for this course.** Chapter 5's dragon "flies up" with
`y −= 2` (screen convention, y down) while Chapter 11's gravity is
`(0, −9.81)` with the floor at `y = 0` (physics convention, y up). Both are
fine; the sign of `cross2d` ("left" vs "right") flips between them, so an
engine fixes one convention at the boundary.

### Worked example

```cpp
Quat axis_angle(V3 n, double theta)   // the HALF angle is the double cover
{
    const double s = std::sin(theta / 2), k = 1.0 / norm3(n);
    return { std::cos(theta / 2), n.x * k * s, n.y * k * s, n.z * k * s };
}
M2 su2(Quat q)                        // w I - i (x sx + y sy + z sz)
{
    const C i(0, 1);
    return { C(q.w) - i * q.z, -C(q.y) - i * q.x, C(q.y) - i * q.x, C(q.w) + i * q.z };
}
```

```text
== Chapter 3: homogeneous coordinates, quaternions, SU(2) ==
    T*R maps point (1,0,1) -> (100.00, 51.00), direction (1,0,0) -> (0.00, 1.00)
    |M * rigid_inverse(M) - I|_max = 0.00e+00
    1000 random pairs: |R(ba)v - R(b)R(a)v| <= 1.78e-15, |U(ab) - U(a)U(b)| <= 2.48e-16, |det U - 1| <= 4.44e-16
    rotate by 2pi about z: q = (-1.000, 0.000k), vector moved by 6.28e-16; by 4pi: q = (1.000, -0.000k)
    R_y(pi)R_x(pi) = -1.000k, R_x(pi)R_y(pi) = 1.000k: same SO(3) rotation, spinors differ by a sign
    2.5 rad in 10 steps: slerp step 0.2500..0.2500 rad, nlerp step 0.2030..0.2866 rad
```

The program also asserts `i² = j² = k² = ijk = −1` exactly, and that the
two orders of the π rotations move a test vector identically.

### Exercises

1. Derive `[R t; 0 1]⁻¹` and show why it needs no division.
2. Show that `q ↦ (v ↦ q v q*)` has kernel {±1}, and conclude that
   SO(3) ≅ SU(2)/ℤ₂.
3. Repeated quaternion multiplication in `float` drifts off the unit
   sphere. Estimate the drift per multiply and decide how often an engine
   must renormalize.
4. In 2D, `Spin(2)` is again a circle double-covering SO(2) via `z ↦ z²`.
   Why does no 2D engine bother with it, while every 3D engine uses the
   3D double cover?

<details><summary>Hints</summary>

1. Solve `R p + t = p′` for `p`: `p = Rᵀ(p′ − t)`; `Rᵀ = R⁻¹` for
   orthogonal `R`.
2. `q v q* = v` for all pure `v` forces `q` real; unit norm gives ±1.
3. Each product adds O(ε) ≈ 6e-8 relative error to the norm, a random walk
   (or worse, a bias); renormalizing every frame, or every few hundred
   compositions, keeps it at the rounding level.
4. SO(2) is already a circle: one angle (or one unit complex number
   acting by `v ↦ z v`) parametrizes it globally, without singularities,
   and it is abelian. SO(3) has no singularity-free 3-parameter chart and
   fundamental group ℤ₂; S³ = SU(2) is its simply connected cover and the
   smallest smooth global parametrization, which is what engines want.

</details>

### Test sketch

```cpp
PROPERTY(Quat, CompositionMatchesSequentialRotation, a, b: random unit quats, v: vec3) {
    ASSERT_NEAR(rotate(b * a, v), rotate(b, rotate(a, v)), 1e-12);
}
TEST(Quat, DoubleCover) {
    ASSERT_EQ(axis_angle(z, 2*pi), -Quat{});  ASSERT_NEAR(rotate(axis_angle(z, 2*pi), v), v, 1e-12);
}
TEST(Mat3, RigidInverse) { ASSERT_NEAR(M * rigid_inverse(M), I, 1e-12); }
```

---

## 4. Templates & the STL

### Theory

**Templates are compile-time code generation with structural typing.** Each
distinct argument list instantiates a fresh function or class
(monomorphization), so `my_clamp<int>` and `my_clamp<float>` compile to
specialized, inlinable code: zero runtime cost, paid for in compile time and
code size. Lookup is two-phase: non-dependent names are bound at
definition, dependent names at instantiation.

**Concepts make the requirements explicit.** A concept is a compile-time
predicate on types, built from *atomic constraints* (requires-expressions,
type traits) joined by `&&` and `||`. It improves error messages, but its
more interesting property is **subsumption**: if constraint P's normal form
implies Q's, an overload constrained by P is *more specialized* than one
constrained by Q and wins. `InnerProductSpace = VectorSpace && has dot`
therefore refines `VectorSpace`, and the more capable overload is picked
without any tag dispatch or `enable_if`. Concepts are structural (any type
with the right expressions satisfies them), unlike Rust traits, which are
nominal (a type must opt in with `impl`).

A math library is the natural place for this: `lerp` needs a vector space,
a norm needs an inner product, `slerp` needs a group action. Constraining
each algorithm by the *algebraic structure* it uses documents the
mathematics and rejects nonsense at the call site (a `std::string` has `+`
but no scalar multiplication, so it is not a vector space).

### Worked example

```cpp
template <typename V>
concept VectorSpace = requires(V a, V b, double s) {
    { a + b } -> std::same_as<V>;
    { a - b } -> std::same_as<V>;
    { a * s } -> std::same_as<V>;
};
template <typename V>
concept InnerProductSpace = VectorSpace<V> && requires(V a, V b) {
    { dot(a, b) } -> std::convertible_to<double>;
};
template <VectorSpace V>       GenericTag norm_kind(V);
template <InnerProductSpace V> EuclidTag  norm_kind(V);   // wins by subsumption

static_assert(!VectorSpace<std::string>, "string + string exists, string * double does not");
static_assert(lerp(0.0, 10.0, 0.25) == 2.5, "evaluated by the compiler");
```

```text
== Chapter 4: concepts and subsumption ==
    lerp<V2>((0,0),(10,20),0.25) = (2.5, 5); lerp<double> folded at compile time
    norm_kind(V2) -> InnerProductSpace overload (subsumption); VectorSpace<std::string> = false
```

### Exercises

1. Is `Quat` a `VectorSpace` under these operations? Is `lerp` of two unit
   quaternions a rotation?
2. Why does subsumption fail if `InnerProductSpace` is written with its own
   copy of the `a + b` requirement instead of naming `VectorSpace<V>`?
3. Constrain `Grid<T>` so `Grid<std::unique_ptr<int>>` fails with a clear
   message, and explain which member would otherwise fail to compile.

<details><summary>Hints</summary>

1. Yes (ℝ⁴); no: the result is off the unit sphere, which is why `nlerp`
   normalizes.
2. Subsumption compares atomic constraints by *identity* of the expression
   in the source, not by meaning; a re-typed copy is a different atomic
   constraint, so neither overload is more specialized and the call is
   ambiguous.
3. `requires std::copy_constructible<T>`: the constructor's
   `vector(n, fill)` copies `fill`.

</details>

### Test sketch

```cpp
static_assert(VectorSpace<Vec2> && InnerProductSpace<Vec2>);
static_assert(!VectorSpace<std::string>);
static_assert(std::is_same_v<decltype(norm_kind(Vec2{})), EuclidTag>);
```

---

## 5. Polymorphism & Virtual Dispatch

### Theory

**Object and vtable layout (Itanium C++ ABI**, used by GCC and Clang on
Linux and macOS**).** A polymorphic object starts with a *vptr*; data
members follow. The vptr points into the class's vtable, which is laid out
as

```text
vtable[-2]  offset-to-top   (0 for a primary base)
vtable[-1]  &typeinfo       (what typeid / dynamic_cast read)
vtable[ 0]  ~Shape  (complete-object destructor, D1)
vtable[ 1]  ~Shape  (deleting destructor, D0)
vtable[ 2]  area()
```

All objects of one dynamic type share one vtable, so the vptr *is* the
dynamic type at run time. A virtual destructor costs two slots, which is why
`area()` sits at byte offset 16 below.

**A virtual call is load, load, indirect branch**: `mov (%rdi),%rax` (the
vptr), then `jmp *16(%rax)` (the slot). The loads usually hit L1; the real
costs are (a) the call cannot be inlined, so no constant propagation or
vectorization across it, and (b) the indirect branch must be *predicted*.
Modern predictors learn the target per call site and history; a random
sequence of two dynamic types mispredicts about half the time.

**Devirtualization** turns the indirect call into a direct (inlinable) one
whenever the compiler can prove the target:

- the static type is `final` (or the method is `final`);
- the dynamic type is known locally (the object was constructed in view);
- *speculatively*: the compiler guesses a likely target, compares the
  vtable slot against it, inlines on a hit and falls back to the indirect
  call on a miss. GCC does this at `-O2` from the class hierarchy.

### Worked example

`theory_devirt.cpp` at `-O2` (the four functions are asserted on):

```text
area_via_base:                      area_via_nonfinal:
	movq	(%rdi), %rax              	movq	(%rdi), %rax
	jmp	*16(%rax)                 	leaq	_ZNK6Square4areaEv(%rip), %rdx
area_via_final:                     	movq	16(%rax), %rax
	movss	8(%rdi), %xmm1            	cmpq	%rdx, %rax
	movss	.LC0(%rip), %xmm0         	jne	.L12
	mulss	%xmm1, %xmm0              	movss	8(%rdi), %xmm0
	mulss	%xmm1, %xmm0              	mulss	%xmm0, %xmm0
	ret                               	ret
area_local_object:                  .L12:
	movss	.LC1(%rip), %xmm0   (9.0f)	jmp	*%rax
	ret
```

and the run, which also reads the vptr of live objects (by `memcpy` of the
object representation) and the RTTI slot it points next to:

```text
== Chapter 5: vtables, devirtualization, branch prediction ==
    sizeof(Plain) = 4, sizeof(Circle) = 16 (vptr + scale + r), offset of scale = 8
    two Circles share a vptr: yes; Square's differs: yes; vtable[-1] == &typeid(Circle): yes; vtable[-2] (offset-to-top) = 0
    [ok] area_via_base      indirect jump through vtable slot 2
    [ok] area_via_final     final: devirtualized and inlined
    [ok] area_via_nonfinal  speculative: compare slot, inline on hit
    [ok] area_local_object  known dynamic type: constant-folded
    2000000 virtual calls, 2 types: sorted 2.91 ns/call, shuffled 7.32 ns/call (2.5x: indirect-branch mispredictions)
```

The two loops call the *same two objects*, so there is no cache effect: the
4.4 ns difference is misprediction. At a ~50% miss rate that is about 9 ns,
or roughly 18 cycles at 2.1 GHz, per mispredicted indirect branch. This is
the measured reason renderers sort draw lists by type and material before
submitting, and why ECS replaces "a list of polymorphic objects" by "one
dense array per type".

### Exercises

1. Add a second base class with its own virtual function to `Circle`. What
   is `sizeof(Circle)` now, and what does `offset-to-top` hold in the
   second vtable?
2. Why must a base-class destructor be virtual, in vtable terms?
3. Replace `std::vector<Shape*>` by `std::vector<std::variant<Circle,
   Square>>` and `std::visit`. Predict the sorted/shuffled ratio.

<details><summary>Hints</summary>

1. Two vptrs: with g++ 13 `sizeof` becomes 32, the `Other` subobject sits
   at offset 16, and its vtable's offset-to-top is −16, which is how
   `dynamic_cast<void*>` and the deleting destructor (through a thunk) find
   the complete object.
2. `delete base_ptr` calls through slot D0 to reach the *derived* deleting
   destructor; without `virtual` it calls `~Base` directly and the derived
   part is never destroyed (UB).
3. `std::visit` compiles to a jump table on the index: still an indirect
   branch, similar ratio; an `if` on the index plus inlining can become
   branchless and remove the effect.

</details>

### Test sketch

```cpp
CI_STEP("codegen") { g++ -O2 -S theory_devirt.cpp; assert_asm("area_via_final", no="*"); }
TEST(Dispatch, SortedIsNotSlower) { ASSERT_LE(time(sorted), 1.1 * time(shuffled)); }   // perf CI, loose bound
```

---

## 6. Move Semantics & Smart Pointers

### Theory

**Value categories.** Every expression is an lvalue (has identity, cannot
be moved from implicitly), an xvalue (has identity, may be moved from:
`std::move(x)`, which is only a cast to `T&&`) or a prvalue (a pure value
that initializes an object). Overload resolution between `T(const T&)` and
`T(T&&)` is what "move" means; nothing moves unless a move constructor or
assignment is selected.

Three rules decide most real code:

1. **Guaranteed elision (C++17).** A prvalue initializes its final object
   directly. `Buffer b = make_prvalue();` performs no copy and no move,
   and does not even require a move constructor to exist.
2. **NRVO** for a named local in `return b;` is permitted but not
   required; if it does not happen, the return is an implicit move.
3. **`std::move` of a `const` object** yields `const T&&`, which cannot
   bind to `T&&`, so the copy constructor is selected. Silently.

**Moving is O(1) because it transfers ownership of the representation**:
for `std::vector`, three pointers. The moved-from vector is empty; in
general a moved-from object is "valid but unspecified", which is enough
for destruction and assignment.

**Ownership graphs.** `unique_ptr` makes ownership a tree, which is why
destruction order is well defined. `shared_ptr` makes it a DAG with
reference counts (atomic increments on every copy); cycles leak, and
`weak_ptr` is the edge that does not own, used for back-references and
caches (Chapter 6's asset watcher).

### Worked example

```cpp
Buffer a = make_prvalue();            // return Buffer(1000);
Buffer b = make_named();              // Buffer b(1000); ...; return b;
const Buffer frozen(10);
Buffer c = std::move(frozen);         // const&& binds to the COPY constructor
```

```text
== Chapter 6: move semantics ==
    return prvalue : 0 copies, 0 moves (guaranteed elision)
    return named   : 0 copies, 0 moves (NRVO applied)
    std::move(const): 1 copies, 0 moves (silently a copy)
    64 MB vector: copy 34.06 ms, move 0.04 us; moved.data() == old data(): yes, source empty: yes
```

The copy time includes first-touch page faults on the destination, which is
what a real copy of fresh memory pays as well. The move is a few pointer
stores, and the data pointer is preserved exactly.

### Exercises

1. Make `make_named` return one of two named locals depending on a flag.
   What happens to NRVO, and what do the counters show?
2. Explain why `return std::move(local);` is a pessimization.
3. Build a parent/child scene graph with `shared_ptr` both ways, show the
   leak with a counter, and fix it with `weak_ptr`.

<details><summary>Hints</summary>

1. The compiler cannot place both locals in the return slot; one path
   moves (1 move, 0 copies).
2. It turns the return expression into an xvalue, which disables NRVO and
   forces a move where none was needed (`-Wpessimizing-move` warns).
3. Parent owns children (`shared_ptr`), children observe the parent
   (`weak_ptr`).

</details>

### Test sketch

```cpp
TEST(Move, PrvalueIsElided)  { reset(); Buffer b = make_prvalue(); ASSERT_EQ(copies + moves, 0); }
TEST(Move, ConstMoveCopies)  { reset(); const Buffer f(1); Buffer c = std::move(f); ASSERT_EQ(copies, 1); }
TEST(Move, VectorKeepsStorage) { auto p = v.data(); auto w = std::move(v); ASSERT_EQ(w.data(), p); }
```

---

## 7. Memory & Performance

### Theory

**The hierarchy is a latency staircase.** Each level is larger and slower:
registers, L1 (tens of KiB, ~4–5 cycles), L2 (~MiB, ~15 cycles), L3 (shared,
tens to hundreds of MiB, 40–70+ cycles on large server meshes), DRAM (~100 ns).
The right experiment is a **pointer chase** over a random *single-cycle*
permutation (Sattolo's algorithm), one node per 64-byte line: every load
depends on the previous one, so neither out-of-order execution nor the
prefetcher can hide the latency, and the time per load *is* the latency of
whatever level holds the working set. Beyond a few MiB, TLB misses add page
walks on top (4 KiB pages: 64 MiB is 16 384 pages).

**Bandwidth and Little's law.** Streaming is not latency-bound: the core
keeps many line fills in flight. Little's law, `concurrency = throughput ×
latency`, connects the two numbers measured below: 9.1 GB/s × 130 ns ≈
1.2 KB ≈ 18 lines in flight per core, consistent with a core's line-fill
buffers plus L2 prefetch streams. One core cannot saturate the memory
system; that is Chapter 14's ceiling.

**AoS vs SoA as a traffic model.** Updating `position += velocity·dt`
touches 16 bytes of each particle. In AoS the 32-byte particle (29 bytes
of fields, padded) brings its whole line share in and writes the dirty
line share back: ≈ 64 B of traffic per particle-step. In SoA the loop
reads `px, py, vx, vy` (16 B) and writes `px, py` (8 B): 24 B. The model
predicts a 64/24 = 2.67× speedup for a bandwidth-bound loop. SoA wins
more than that in practice because contiguous `float` arrays vectorize
into full-width SIMD loads, while the AoS loop does strided, partial
loads. The **roofline** view: the update does 4 flops per 24 bytes
(0.17 flop/B), far left of any CPU's ridge point, so it is memory bound
and layout is the only lever.

### Worked example

```cpp
double chase_ns(std::size_t bytes, std::size_t steps)   // Sattolo cycle, 64 B nodes
{
    ...
    for (std::size_t i = n - 1; i > 0; --i) {
        std::uniform_int_distribution<std::size_t> pick(0, i - 1);
        std::swap(perm[i], perm[pick(rng)]);
    }
    for (std::size_t i = 0; i < n; ++i) nodes[i].next = &nodes[perm[i]];
    ...
}
static_assert(sizeof(ParticleAoS) == 32, "29 bytes of fields, padded to 32");
```

```text
== Chapter 7: latency staircase, bandwidth, AoS vs SoA ==
    pointer chase (ns/load):  16KB=1.8  256KB=5.7  4MB=35.0  64MB=129.8
    streaming read, 256 MB: 9.1 GB/s
    4000000 particles x 10 steps: AoS 74.5 ms (34.4 GB/s of line traffic), SoA 24.1 ms (39.9 GB/s); speedup 3.09x, traffic model predicts 2.67x
```

On this host 16 KB sits in L1 (1.8 ns ≈ 4 cycles), 256 KB in L2, and
4 MB in L3. Because `lscpu` reports a 260 MiB L3, the 64 MB point is still
nominally L3: its 130 ns is far-L3 on a large mesh plus page walks, which
on a desktop with a 32 MiB L3 would be DRAM. The particle arrays here
(128 MB AoS) likewise live mostly in that L3, which is why the "GB/s of
line traffic" exceeds the single-core DRAM streaming figure. (An earlier
run on the same host measured 4.22× for AoS/SoA; the ratio moves with
vectorization and frequency, the direction does not.)

### Exercises

1. Add a "hot/cold split" layout: `struct Hot { Vec2 p, v; }` in one
   array, the rest in another. Predict its traffic and speed relative to
   AoS and SoA.
2. Compute the arena allocator's worst-case wasted bytes for a sequence of
   allocations with alignments 1, 8, 1, 8, …
3. Why does `std::vector<bool>` (used in the course's `ParticlesSoA`) make
   a poor SoA column for a hot flag?

<details><summary>Hints</summary>

1. 16 B per particle in, 16 B dirty out: 32 B, between the two; it also
   vectorizes reasonably (AoSoA if you go further).
2. Up to `align − 1` = 7 bytes per 8-aligned allocation after a 1-byte one.
3. It is a bit-packed proxy container: no `bool*`, read-modify-write of
   shared words, and data races if threads write neighbouring flags.

</details>

### Test sketch

```cpp
static_assert(sizeof(ParticleAoS) == 32);       // layout is a reviewed contract
TEST(Particles, LayoutsAgree)  { update_aos(); update_soa(); ASSERT_EQ(aos[i].px, soa.px[i]); }
PERF_TEST(Particles, SoaFaster) { ASSERT_GT(time(aos), 1.2 * time(soa)); }   // nightly, pinned machine
```

---

## 8. Entity Component System

### Theory

**An archetype is the set of component types an entity has**, encoded as a
bitmask signature. All entities with the same signature live in one table
whose columns are dense arrays, one per component (SoA from Chapter 7). A
system's query is a signature `Q`; it visits every table whose signature
`S ⊇ Q` and runs a tight loop over the columns. Iteration cost is
O(#archetypes + #matching entities), all of it sequential memory traffic.

Compare the course's teaching `World`, one hash map per component: the
movement system iterates `velocities` and *joins* to `transforms` with a
hash lookup per entity. Every step is a dependent load to a random bucket:
O(n) work, but at Chapter 7's random-access latency rather than streaming
bandwidth.

**The price is structural change.** Adding or removing a component moves
the entity to another table: copy its row (O(#components)) and
swap-remove the old row, which moves the *last* entity of the old table
into the hole and must update that entity's `(table, row)` index. This is
the invariant to test. Engines therefore batch structural changes
(command buffers applied at a sync point) exactly like Chapter 8's
deferred reaping.

Design space: archetypes (Unity DOTS, flecs, Bevy) optimize iteration;
sparse sets (EnTT) give O(1) add/remove and pay at join time; both use
generational entity handles (`index | generation << 24`) so that a stale
handle to a recycled slot is detected rather than silently aliased.

### Worked example

```cpp
void add_velocity(Entity e, V2 v)
{
    auto [a, row] = where_[e];
    if (archs_[a].sig & kVel) return;
    const int b = table_for(archs_[a].sig | kVel);
    Archetype& from = archs_[a]; // after table_for: no more reallocation
    push_row(archs_[b], e, (from.sig & kPos) ? from.pos[row] : V2{}, v,
             (from.sig & kHp) ? from.hp[row] : 0);
    where_[e] = { b, archs_[b].size() - 1 };
    swap_remove(from, row);       // also re-points the entity moved into `row`
    ++migrations_;
}
```

```text
== Chapter 8: archetype ECS vs hash-map tables ==
    200000 entities in 4 archetypes; 20 movement frames: hash maps 19.87 ms, archetypes 2.49 ms (8.0x); max |diff| = 0
    add_velocity to every 4th entity: 50000 migrations, entity->(table,row) index consistent: yes
```

The two worlds compute bit-identical positions (same operations in the same
order per entity); only the memory access pattern differs. The comment
"after `table_for`" marks a real bug class: `table_for` may grow
`archs_`, invalidating any reference taken before it.

### Exercises

1. Add generation counters to `Entity` and make `destroy` + `create` reuse
   indices. Write the test that a stale handle is rejected.
2. Implement a deferred command buffer for `add_velocity` during
   iteration. What goes wrong without it?
3. When does the sparse-set design beat archetypes? Give a workload.

<details><summary>Hints</summary>

1. `alive(e) = generations[index(e)] == generation(e)`.
2. Migration during `each()` moves rows the loop has not visited yet (or
   visits one twice) and can reallocate the column being iterated.
3. Components toggled every frame (status effects, "is_visible" tags):
   archetype migrations dominate; sparse sets just flip membership.

</details>

### Test sketch

```cpp
PROPERTY(Ecs, LocationIndexConsistent, ops: random sequence of create/add/remove) {
    apply(ops);
    for (e : alive) ASSERT_EQ(table(e).ents[row(e)], e);
}
TEST(Ecs, ArchetypeMatchesReference) { run(map_world, arch_world, 20); ASSERT_EQ(positions(a), positions(b)); }
```

---

## 9. Game Loop & Timing

### Theory

**The accumulator is a phase accumulator.** With frame time `F` and step
`Δ`, the loop

```text
acc += F;  n = floor(acc / Δ);  acc -= n·Δ;  α = acc / Δ
```

is exactly the phase accumulator of a numerically controlled oscillator
(DDS): the step count per frame is `floor((k+1)r) − floor(kr)` with
`r = F/Δ`, a Beatty sequence (a *mechanical word*: Sturmian when `r` is
irrational, periodic when `r = p/q` is rational, as here). Its average over
`N` frames is within `1/N` of `r`, and exactly `r` over whole periods. With
integer ticks the loop **conserves time**: `simulated + acc = real`, with
nothing created or lost. In `float` seconds it does not; see the drift
measurement below.

**Rendering is sampling.** The simulation produces a trajectory sampled at
`1/Δ` (60 Hz); the display samples it again at `1/F` (50 Hz).

- *Without interpolation* the display shows the latest sim state: a
  zero-order hold of the 60 Hz sequence resampled at 50 Hz. Per-frame
  displacement follows the step pattern `1 1 1 1 2`, a periodic modulation
  with period 5 frames, i.e. 10 Hz at the 50 Hz display, and a harmonic at
  20 Hz. That is judder, and the DFT below finds exactly those two lines.
  In general the lines are the step rate's harmonics aliased into the
  display's band; for 60 on 50 Hz the fundamental happens to equal the
  "beat" |60 − 50|, but that coincidence does not generalize (at 144 Hz,
  |60 − 144| = 84 Hz is above Nyquist and is not a line).
- *With interpolation* the display shows `lerp(prev, cur, α)`, which is
  the state at time `real − Δ`: a first-order hold. For constant velocity
  a first-order hold reconstructs the trajectory exactly, so the displayed
  motion is uniform (standard deviation at rounding level). The 0.4061 below
  is measured over frames 3–50, which is not a whole number of periods;
  over whole periods the standard deviation of `1 1 1 1 2` is exactly 0.4.
  The price is a
  fixed latency of one step, 16.7 ms. Extrapolation removes the latency and
  pays with overshoot whenever velocity changes.

**The spiral of death is an unstable linear recurrence.** If one step
costs `c` real seconds, a frame that ran `n` steps lasts about `R + c·n`,
so the next frame must run `n′ ≈ (R + c·n)/Δ` steps. For `c > Δ` the map
`n ↦ R/Δ + (c/Δ)·n` has slope > 1 and the step count grows geometrically
(ratio → 1.2 below). Clamping the frame time is a saturation nonlinearity
that bounds the map: the game runs in slow motion instead of freezing. This
is a control loop, and the clamp is its anti-windup.

**Float clocks.** At `t ≈ 3600 s` a `float` has a spacing of 2⁻¹² s
≈ 0.24 ms, and every `t += 1/60` rounds to that grid. The rounding error
per add is the same for every add within one binade (one power-of-two
range of `t`) and changes size and sign from binade to binade, so the
errors accumulate instead of averaging out. After one hour the clock is
off by seconds. Keep time as integer
ticks (or `double`) and derive `float` deltas from differences.

Integrator stability belongs to the same loop (the step `Δ` limits how
stiff a spring may be); it is analysed in Chapter 11.

### Worked example

```cpp
/* Integer ticks: 1 tick = 1/6000 s, so 60 Hz = 100 ticks and 50 Hz = 120. */
while (r.acc >= dt) { prev = cur; cur += speed * dt; r.acc -= dt; r.sim_ticks += dt; ++steps; }
const double alpha = static_cast<double>(r.acc) / static_cast<double>(dt);
r.shown_raw.push_back(cur);
r.shown_interp.push_back(prev + (cur - prev) * alpha);
```

```text
== Chapter 9: fixed timestep as a sampling problem ==
    steps per 50 Hz frame: 1 1 1 1 2 1 1 1 1 2 ...  (60 steps in 1 s)
    displayed motion per frame: stddev 0.4061 (no interpolation) vs 2.52e-15 (interpolated); judder spectrum has lines at 10 20 Hz
    1 h of t += 1/60: float t = 3597.207 s (error -2.793 s), double error 1.82e-08 s
    step cost 1.2 dt, steps/frame unclamped: 2 3 5 7 9 12 15 19 24 30 37 45; frame time clamped to 2.5 dt: 2 2 3 2 3 2 3 2 3 2 3 2
```

The program asserts `sim_ticks + acc == real_ticks` exactly.

### Exercises

1. With `Δ = 1/60` and a 144 Hz display, what is the step pattern, and
   where are the judder spectrum's lines without interpolation? (Is
   |60 − 144| among them?)
2. Show that the interpolated display time is `real − Δ`, independent of
   the frame-time sequence.
3. The course's `demo_game_loop` keeps `accumulator` in `float` seconds.
   After how long does a `float` accumulator of frame times become unable
   to represent a 1 ms frame?

<details><summary>Hints</summary>

1. `r = 60/144 = 5/12`: steps `0 0 1 0 1 0 0 1 0 1 0 1` (5 per 12 frames);
   the pattern repeats at 12 Hz, so lines at multiples of 12 Hz.
2. Displayed time `= sim_time − Δ + α·Δ = sim_time − Δ + acc = real − Δ`.
3. The accumulator stays below `Δ`, so it never grows: the drift problem
   is in an absolute clock `t`, not in the accumulator. (A float `t`
   loses 1 ms resolution once its spacing exceeds 1 ms, at t = 2¹⁴ s ≈ 4.5 h.)

</details>

### Test sketch

```cpp
PROPERTY(Loop, TimeIsConserved, frames: random tick durations) {
    auto r = run_loop(frames, dt);  ASSERT_EQ(r.sim_ticks + r.acc, sum(frames));
}
TEST(Loop, InterpolationRemovesJudder) { ASSERT_LT(stddev(diff(r.shown_interp)), 1e-12); }
TEST(Loop, ClampBoundsSteps) { ASSERT_LE(max(steps_with_clamp(slow_steps)), 3); }
```

---

## 10. Events & Input

### Theory

**The observer pattern inverts a dependency**: the publisher knows an
interface (the bus), not its consumers. Three design decisions determine
whether a bus is correct, and the course's `EventBus` makes two of them:

1. **When handlers run.** *Immediate* dispatch runs handlers inside
   `publish`, in the middle of the publisher's update, with its invariants
   possibly broken. *Deferred* dispatch (the course's queue) runs them at
   one point in the frame. With a **double-buffered** queue, events
   published *during* dispatch wait for the next one.
2. **Feedback.** A handler cycle A → B → A under immediate dispatch is
   unbounded recursion: an *algebraic loop*, in control terms. Deferral
   inserts a unit delay `z⁻¹` into every edge, so a cycle becomes a
   difference equation evaluated one hop per frame. A single-queue
   `dispatch()` that drains until empty (the course's first version) never
   returns on a cycle; the double buffer below, which the course's
   `EventBus` now uses too, bounds work per frame.
3. **Lifetimes.** A handler capturing `this` of a UI panel outlives the
   panel unless something removes it. Returning an RAII `Subscription`
   whose destructor unsubscribes makes the lifetime of the edge equal the
   lifetime of the subscriber. Removal during dispatch must not invalidate
   the iteration: mark-dead plus compaction after the loop, and index-based
   iteration that tolerates appends.

Cost model: `std::function` is type erasure, one indirect call per
delivery plus a possible heap allocation for captures larger than its small
buffer. Delivery is O(events × subscribers of that type).

### Worked example

```cpp
template <typename E>
void publish(E event)                 // deferred: queued for the NEXT dispatch()
{
    pending_.push_back([this, ev = std::move(event)] { deliver(typeid(E), &ev); });
}
std::size_t dispatch()
{
    std::vector<std::function<void()>> now;
    now.swap(pending_); // double buffer: new events wait a frame
    for (auto& d : now) d();
    compact();
    return now.size();
}
```

```text
== Chapter 10: event bus — lifetimes, reentrancy, feedback ==
    audio heard 2 hits, UI saw 12 damage (unsubscribed by RAII after the first)
    Ping<->Pong cycle, events delivered per frame: 1 1 1 1 1 (bounded: one hop per frame)
```

A third check (asserted, not printed) unsubscribes a handler from inside
itself while two events are queued; it runs exactly once.

### Exercises

1. A first version of the course's `EventBus::dispatch()` drained its one
   queue with `while (!queue_.empty())`. Give it a `Ping`/`Pong` cycle.
   What does `dispatch()` do? Fix it with one line.
2. Two handlers of the same event must run in a fixed order (physics
   before audio). How do you express priority without coupling them?
3. Why is `std::unordered_map<EventType, …>` safe to iterate here, but
   `std::unordered_map<Entity*, …>` would break replay determinism?

<details><summary>Hints</summary>

1. It never returns (the queue refills while draining). Swap the queue into
   a local before draining, as `main.cpp` now does.
2. Integer priority on subscribe, stable-sorted handler list; or separate
   phases (two buses).
3. Iteration order of an unordered map depends on hash values; pointer
   keys hash addresses, which differ between runs (ASLR).

</details>

### Test sketch

```cpp
TEST(Bus, SubscriptionLifetime) { { auto s = bus.subscribe<E>(f); } bus.publish(E{}); bus.dispatch(); ASSERT_EQ(calls, 0); }
TEST(Bus, FeedbackIsOneHopPerFrame) { cycle(); for (5x) ASSERT_EQ(bus.dispatch(), 1); }
TEST(Bus, SelfUnsubscribeDuringDispatch) { ...; ASSERT_EQ(calls, 1); }
```

---

## 11. Collision & Physics

### Theory: integrators

Every smooth system is locally a set of oscillator modes, so the harmonic
oscillator `ẍ = −ω²x` is the test problem. Each one-step method is a linear
map `A(hω)` on `(x, v)`, and its eigenvalues decide everything:

| Method | Map | |λ| | Energy over n steps |
|---|---|---|---|
| explicit Euler | `x += h v; v −= h ω² x_old` | √(1 + h²ω²) > 1 | grows as (1 + h²ω²)ⁿ |
| semi-implicit (symplectic) Euler | `v −= h ω² x; x += h v_new` | 1 if hω < 2 | bounded, error ≤ h/(2 − h) for ω = 1 |
| velocity Verlet | half kick, drift, half kick | 1 if hω < 2 | bounded, O(h²) |
| RK4 | classical | 1 − h⁶ω⁶/144 + … | decays linearly in n |

**Semi-implicit Euler is symplectic.** Its matrix
`A = [[1 − h²ω², h], [−hω², 1]]` has `det A = 1`: it preserves phase-space
area (Liouville's theorem, which for one degree of freedom *is* the
symplectic condition). Its trace is `2 − h²ω²`, so for `hω < 2` the
eigenvalues are a conjugate pair on the unit circle and nothing grows. More
strongly, backward error analysis says a symplectic method exactly
conserves a **modified (shadow) Hamiltonian** close to the true one. For
this method it is

```text
H̃ = v² + ω² x² − h ω² x v
```

which the run below conserves to 2·10⁻¹⁴ over 10⁵ steps. The true energy
then oscillates within a band, `2E = H̃ + hω²xv`, whose maximum on the
invariant ellipse gives the measured 5.26·10⁻² = h/(2 − h) at h = 0.1.

**Order is not everything.** RK4 is fourth order, but not symplectic: its
amplification factor is slightly below 1, so energy decays by h⁶/72 per
step, *linearly forever*. After 10³ steps it beats Verlet; after 10⁵ steps
it has drifted to 1.39·10⁻³ while Verlet is still inside its 2.5·10⁻³ band.
Over the long horizons of a game (or a planetary orbit), a bounded error
beats a small secular one.

**Stability bound as a sampling bound.** Symplectic Euler is stable iff
`hω < 2`. At 60 Hz this caps the stiffest spring at ω = 120 rad/s
(19.1 Hz). Compare Nyquist, `ω < π/h`: the integrator fails before the
sampling theorem would. Stiff contacts at game rates therefore need
substepping, implicit integration, or position-based constraint solvers
(PBD/XPBD) rather than stiffer springs.

### Theory: collision

**Separating axis theorem.** Two convex sets are disjoint iff some line
separates them (Hahn–Banach / separating hyperplane theorem). For convex
polygons the candidate axes are finite: the edge normals of both polygons.
Project both onto each axis, compute the overlap
`min(maxA − minB, maxB − minA)`; any negative overlap proves separation, and
the axis of *smallest* positive overlap is the **minimum translation vector
(MTV)**, exactly what the course's `aabb_penetration` computes for the two
AABB axes. Cost O((n + m)²) naively, O(n + m) with support-point hill
climbing.

**Minkowski difference.** `A ⊖ B = {a − b}` is convex when A and B are, and
`A ∩ B ≠ ∅ ⇔ 0 ∈ A ⊖ B`. Collision detection is a point-in-convex-set
query, and the penetration depth is the origin's distance to the boundary
of `A ⊖ B`. The SAT axes are precisely the edge normals of `A ⊖ B`, which
is why SAT's MTV and the Minkowski depth agree exactly (verified below on
1072/1072 overlapping pairs).

**GJK** never builds `A ⊖ B`. It needs only the **support function**
`s_{A⊖B}(d) = s_A(d) − s_B(−d)`, and walks a simplex (point, segment,
triangle in 2D) inside `A ⊖ B` toward the origin. Any convex shape with a
support function plugs in: polygons, discs, capsules, convex hulls of
meshes, even rounded or swept shapes. That generality, plus convergence in
a handful of iterations, is why GJK (with EPA for depth) is the narrow
phase of most physics engines.

**Tunnelling.** All of these tests are *discrete*: they sample positions
once per step. An object moving more than its own size per step can pass
through a thin obstacle between samples (the mini game's player moves 2
tiles per frame). Continuous collision detection solves for time of impact
along the relative motion (swept SAT, conservative advancement).

### Worked example

```cpp
class Integrator {                     // one interface, four methods
public:
    virtual ~Integrator() = default;
    virtual const char* name() const = 0;
    virtual State step(State s, double h, double w2) const = 0;
};
class SemiImplicitEuler final : public Integrator {   // the course's integrate()
    State step(State s, double h, double w2) const override
    {
        const double v = s.v - h * w2 * s.x;
        return { s.x + h * v, v };
    }
};

class ConvexShape { public: virtual V2 support(V2 d) const = 0; ... };   // Polygon, Disc
bool gjk(const ConvexShape& A, const ConvexShape& B, int* iterations);
```

```text
== Chapter 11: integrators, SAT, Minkowski difference, GJK ==
    oscillator w=1, h=0.1: |E/E0 - 1| after 10^3 and 10^5 steps (max over run)
      explicit Euler       1e3:  2.10e+04  1e5:        --  max(1e3) 2.10e+04  rho(h=0.1) 1.004988
      semi-implicit Euler  1e3:  4.26e-02  1e5:  1.75e-02  max(1e3) 5.26e-02  rho(h=0.1) 1.000000
      velocity Verlet      1e3:  5.52e-04  1e5:  2.37e-03  max(1e3) 2.50e-03  rho(h=0.1) 1.000000
      RK4                  1e3:  1.39e-05  1e5:  1.39e-03  max(1e3) 1.39e-05  rho(h=0.1) 1.000000
    semi-implicit Euler: H~ = v^2 + w^2 x^2 - h w^2 x v drifts by 2.05e-14 over 10^5 steps
    stability edge (semi-implicit Euler): rho(hw=1.9) = 1.000000, rho(hw=2.1) = 1.877328; explicit Euler rho(hw=0.01) = 1.000050
    at 60 Hz the stiffest stable spring has w = 2/dt = 120 rad/s (19.1 Hz)
    3000 random polygon pairs (1072 overlapping): SAT==Minkowski 3000, SAT==GJK 3000, SAT depth == origin depth in A-B 1072/1072, GJK iterations <= 5
    same GJK, disc vs polygon (no SAT axis list needed): 3000/3000 agree with exact distance
```

Every number in the table has a closed form: (1.01)¹⁰⁰⁰ − 1 ≈ 2.10·10⁴;
`ρ = √1.01 = 1.004988`; `h/(2 − h) = 0.0526`; Verlet's band `h²/4 =
0.0025`; RK4's decay `10³·h⁶/72 = 1.39·10⁻⁵`. The spectral radius is
computed by applying each `Integrator` to the two basis vectors, so the
same interface serves both the simulation and the analysis. (RK4's ρ prints
as 1.000000 because 1 − 1.4·10⁻⁸ rounds there.)

The course's bouncing-ball demo uses the semi-implicit step at h = 0.1 s
with g = 9.81. Free fall is `hω = 0` and always stable, and the error is
first order: after n steps the height is `y₀ − g h² n(n+1)/2` instead of
`y₀ − g h² n²/2`, so the ball runs ahead of the exact solution by
`g h t / 2` (0.69 m at t = 1.4 s) and reaches the floor during step 14
(t = 1.4 s), before the exact 1.43 s.

### Exercises

1. Show that `det A = 1` for semi-implicit Euler and `det A = 1 + h²ω²` for
   explicit Euler, and interpret both as phase-space area.
2. Verify `H̃(A(x, v)) = H̃(x, v)` symbolically.
3. Add a capsule (`ConvexShape` with support = segment support + radius·d̂)
   and test it against the polygons with the same `gjk`.
4. Extend SAT to OBB vs OBB in 3D. How many axes, and where do the extra
   ones come from?

<details><summary>Hints</summary>

1. Expand the 2×2 determinants. Explicit Euler inflates phase-space area
   by `1 + h²ω²` every step, which *is* its energy growth.
2. Write `H̃ = zᵀQz` with `Q = [[ω², −hω²/2], [−hω²/2, 1]]` and check
   `AᵀQA = Q`.
3. `support(d) = (dot(a, d) > dot(b, d) ? a : b) + d·(r/|d|)`.
4. 15: 3 face normals of each box plus 9 edge-edge cross products (edges of
   the 3D Minkowski difference).

</details>

### Test sketch

```cpp
TYPED_TEST(SymplecticSuite, EnergyBounded) {           // SemiImplicitEuler, VelocityVerlet
    run(1e5 steps); ASSERT_LT(max_rel_energy_error, bound(h));
}
TEST(Integrators, StabilityEdge) { ASSERT_NEAR(rho(se, 1.9), 1, 1e-12); ASSERT_GT(rho(se, 2.1), 1); }
PROPERTY(Collision, SatAgreesWithGjk, a, b: random convex polygons) {
    if (abs(sat(a, b).overlap) > 1e-6) ASSERT_EQ(sat(a, b).overlap > 0, gjk(a, b));
}
```

---

## 12. Renderer Abstraction

### Theory

**One interface, three uses.** An abstract `IRenderer` is the
cross-platform seam (OpenGL, Metal, console), but the same seam makes
**decorators** and **test doubles** free: a `CountingRenderer` that
forwards to any backend and counts calls, a recording renderer that diffs
against golden output in CI, a null renderer for headless servers. The
cost is one indirect call per draw call, which is why production APIs make
draw calls coarse (submit a batch, not a pixel) and sort them (Chapter 5).

**Double buffering is a consistency protocol.** Drawing mutates a back
buffer; `present()` publishes it atomically (a pointer swap on a GPU). A
viewer never observes a half-drawn frame. It is the same
build-aside/commit pattern as copy-and-swap or the double-buffered event
queue of Chapter 10.

**Rasterization is sampling.** A line is a continuous object; the
framebuffer samples it on an integer grid. Bresenham's algorithm decides,
for an x-major line, which `y` to light at each `x` by the sign of the
implicit line function `F(x, y) = dy·x − dx·y` at the midpoint between the
two candidate pixels. The decision variable updates incrementally with
integer additions only, and the invariant it maintains is that the chosen
pixel is within ½ pixel of the ideal line along the minor axis. Two
consequences the tests below check exhaustively:

- exactly `max(|dx|, |dy|) + 1` pixels, 8-connected, all within ½;
- **ties are broken by direction**: when the ideal line passes exactly
  between two pixels, `a → b` and `b → a` can pick different ones. Drawing
  the same edge twice in opposite directions then leaves seams; rasterizers
  canonicalize endpoints or use a consistent tie rule (the top-left rule
  for triangles).

Hard-edged sampling aliases; antialiasing (supersampling, Wu's lines,
coverage masks) is a prefilter applied before sampling, as in any sampled
system.

### Worked example

```cpp
class CountingRenderer final : public IRenderer {     // decorator: same interface, counts, forwards
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void put(int x, int y, char c) override { ++calls; inner_.put(x, y, c); }
    ...
};
std::vector<std::pair<int, int>> line(int x0, int y0, int x1, int y1);   // all-octant Bresenham
```

```text
== Chapter 12: renderer interface, decorator, Bresenham ==
    **..............
    ..***...........
    .....***........
    ........***.....
    ...........***..
    ================
    put() calls seen by the decorator: 43
    625 lines: pixel count != max(|dx|,|dy|)+1: 0, gaps: 0, pixels > 0.5 from the ideal line: 0, a->b differs from b->a: 224
```

The off-screen line contributes 11 calls that the framebuffer clips: the
decorator sees what the game asked for, the backend draws what is visible.

### Exercises

1. Derive the Bresenham update for the octant `0 ≤ dy ≤ dx` from the
   midpoint test, and show the error stays in `[−dx, dx)`.
2. Make `line(a, b)` symmetric by canonicalizing the endpoints. Does the
   ½-pixel property survive?
3. Write a `RecordingRenderer` and a golden-image test for `draw_scene`.

<details><summary>Hints</summary>

1. `d = 2dy − dx` initially; on an E step `d += 2dy`, on an NE step
   `d += 2(dy − dx)`.
2. Yes: canonicalization only changes the tie choice, and a tie is exactly
   ½ from both candidates.
3. Record `(x, y, glyph)` triples; compare against a checked-in file; on a
   mismatch print both frames side by side.

</details>

### Test sketch

```cpp
PROPERTY(Bresenham, Exhaustive, x1, y1 in [-12, 12]) {
    auto px = line(0, 0, x1, y1);
    ASSERT_EQ(px.size(), max(abs(x1), abs(y1)) + 1);
    ASSERT(eight_connected(px) && max_minor_axis_deviation(px) <= 0.5);
}
TEST(Renderer, ClippedDrawsAreSafe) { CountingRenderer c(fb); draw_line(c, 20, 0, 30, 3); ASSERT_EQ(c.calls, 11); }
```

---

## 13. Pathfinding & AI

### Theory

**A* is Dijkstra on reweighted edges.** Given a heuristic `h`, define
reduced costs `c′(u, v) = c(u, v) − h(u) + h(v)`. A path's reduced cost
differs from its true cost by `h(goal) − h(start)`, a constant, so shortest
paths are preserved, and Dijkstra on `c′` expands nodes in order of
`g + h`: that is A*. Dijkstra needs `c′ ≥ 0`, i.e.
`h(u) ≤ c(u, v) + h(v)`, the **consistency** (monotonicity) condition.
This is Johnson's reweighting, or, in a physicist's words, a gauge
transformation of the edge weights by a potential `h`: physics (path
lengths) unchanged, the search's "energy landscape" tilted toward the goal.

Consequences:

- Consistent ⇒ admissible (`h ≤ true remaining cost`) ⇒ the first time the
  goal is popped, its cost is optimal, and each node is expanded at most
  once (a closed set is valid). Manhattan distance is consistent on a
  4-connected unit grid.
- `h = 0` gives Dijkstra; the better `h` approximates the true distance,
  the fewer nodes are expanded.
- **Weighted A*** (`f = g + w·h`, w > 1) is no longer admissible, but its
  cost is bounded by `w · C*`, and it expands far fewer nodes: the standard
  speed/quality dial for games.

**FSM thresholds need hysteresis.** A single distance threshold turns
sensor noise into state chatter: near the boundary every noise sample can
flip the state. Separate *enter* and *leave* thresholds (a Schmitt trigger)
make the state change only when the signal crosses the whole band, so noise
smaller than the band width cannot cause transitions. The `Guard` in the
course uses single thresholds (6 m, 1.5 m).

### Worked example

```cpp
template <typename H>
SearchResult astar(const std::vector<int>& grid, int w, int h, int sx, int sy, int gx, int gy, H heur);

auto zero      = [](int, int, int, int) { return 0.0; };
auto manhattan = [](int x, int y, int gx, int gy) { return double(std::abs(x - gx) + std::abs(y - gy)); };
auto weighted  = [&](int x, int y, int gx, int gy) { return 2.0 * manhattan(x, y, gx, gy); };
```

```text
== Chapter 13: A* heuristics; FSM hysteresis ==
    96x96, 25% walls, corner to corner:
      Dijkstra (h=0)       cost 190, expanded 6924
      A* Manhattan         cost 190, expanded 2505
      weighted A* (2x)     cost 220, expanded 343
    player hovering near 6 m (noisy): Patrol<->Chase transitions 47 with one threshold, 3 with enter<5.5 / leave>6.5
```

Weighted A* paid 16% in path length (220 vs 190, well inside the 2×
bound) for 7.3× fewer expansions than A* and 20× fewer than Dijkstra. The
grid is 75% open, above the site-percolation threshold (≈ 59.3% open), so
corner-to-corner paths exist with overwhelming probability.

### Exercises

1. Prove that weighted A* returns a path of cost at most `w · C*`.
2. Octile distance for 8-connected grids: write it and prove consistency.
3. Add hysteresis to the course's `Guard` for both thresholds and write a
   test with a scripted noisy approach.

<details><summary>Hints</summary>

1. When the goal is popped with `g(goal)`, every node `n` on an optimal
   path still open has `g(goal) ≤ g(n) + w·h(n) ≤ w·(g(n) + h(n)) ≤ w·C*`.
2. `h = max(dx, dy) + (√2 − 1)·min(dx, dy)`; check each of the 8 moves.
3. Chase when `d < 6`, back to patrol when `d > 7`; attack when
   `d < 1.5`, back to chase when `d > 2`.

</details>

### Test sketch

```cpp
PROPERTY(AStar, OptimalWithConsistentHeuristic, grid: random 64x64) {
    ASSERT_EQ(astar(grid, manhattan).cost, astar(grid, zero).cost);
    ASSERT_LE(astar(grid, weighted2).cost, 2 * astar(grid, zero).cost);
}
TEST(Fsm, HysteresisSuppressesChatter) { ASSERT_LE(transitions(noisy_signal, 5.5, 6.5), 4); }
```

---

## 14. Concurrency: A Job System

### Theory

**Amdahl's law**, `S(p) = 1 / ((1 − f) + f/p)`, bounds speedup by the
serial fraction `f`. For memory-bound work there is a second, harder bound:
the memory system. Chapter 7 measured about 9 GB/s for one streaming core;
several cores share the same memory controllers and L3, so a summation
loop scales until the *shared* bandwidth saturates, regardless of core
count. The parallel sum below gets 1.76× on 4 threads (1.95× in another
run). That is not the shape of a serial fraction (Amdahl fits to different
runs disagree), and a shared-bandwidth ceiling is the likeliest
explanation; but the measured rates sit below one core's streaming rate,
so this run does not prove it. GCC 13 at -O2 does not vectorize the
widening sum, which also caps the 1-thread rate.

**False sharing.** Coherence works on 64-byte lines (MESI): a core must own
a line exclusively to write it. Four threads incrementing four *different*
counters in the *same* line force that line to migrate on every write.
A locked read-modify-write (`fetch_add`, which GCC 13 emits as `lock add`
when the result is unused and `lock xadd` when it is used) must own the
line exclusively at each increment and drains the store buffer first, so
the effect is dramatic. A plain `load; store` sequence on the same layout
is much cheaper here: the store waits in the store buffer until the core
owns the line, and the next load is forwarded from the buffer, so the core
rarely stalls on the line. Padding each counter to its own line (`alignas(64)`, or
`std::hardware_destructive_interference_size`) removes the sharing.

**Job-system design.** The course's `ThreadPool` has one queue and one
mutex: correct and simple, and a contention point once jobs are small.
Production schedulers use **work stealing** (per-worker deques, owners pop
LIFO for locality, thieves steal FIFO for big chunks; Chase–Lev deque) and
make job granularity a tuning parameter: overhead per job must be small
compared with work per job. `wait_idle()`'s predicate wait is what makes it
immune to spurious and lost wakeups.

### Worked example

```cpp
struct alignas(64) Packed { std::atomic<long> c[4]; };  // four counters, one cache line
struct alignas(64) Padded { std::atomic<long> c; };  // one counter per line
for (long i = 0; i < iters; ++i) packed.c[t].fetch_add(1, std::memory_order_relaxed);
```

```text
== Chapter 14: false sharing and parallel scaling ==
    4 threads x 5000000 fetch_add on private counters: same cache line 238.3 ms, padded to 64 B 72.6 ms (3.3x)
    (same line with plain load+store instead of a locked add: 6.9 ms — the store buffer hides most of the ping-pong)
    parallel sum of 128 MB:  1T 31.97 ms (x1.00)  2T 26.98 ms (x1.19)  4T 18.14 ms (x1.76)
```

The false-sharing ratio varies with what else the host is doing (6.6× in
another run); the test asserts only > 2×. `Packed` needs `alignas(64)`:
its alignment would otherwise be 8, and its 32 bytes could straddle two
lines. Note the partial sums are stored
8 `long long`s apart, i.e. on separate lines, for exactly this reason.

### Exercises

1. Fit Amdahl's `f` to the 1/2/4-thread sums. Is the fit meaningful?
2. The course's parallel sum stores `partial[c]` once per job. Is it
   exposed to false sharing? When would it be?
3. Sketch a work-stealing deque's two ends and the one race that needs a
   CAS.

<details><summary>Hints</summary>

1. You can fit one, but fits to different runs disagree (0.32 to 0.65):
   the limit is a shared resource, not serial code, so the model is wrong
   and the parameter means nothing.
2. Barely: one write per job at the end. It would matter if the job
   accumulated into `partial[c]` inside the loop.
3. Owner pushes/pops at the bottom, thieves take from the top; the
   owner-pop vs thief-steal race on the last element is resolved by a CAS
   on `top`.

</details>

### Test sketch

```cpp
TEST(ThreadPool, ParallelSumMatchesSerial) { ASSERT_EQ(parallel_sum(data, 4), std::accumulate(...)); }
static_assert(alignof(Padded) == 64);
CI_STEP("tsan") { build -fsanitize=thread; run ThreadPool tests 100x; }
```

---

## 15. Mini Game

### Theory

**Determinism is a property of the whole stack.** A replay or a lockstep
multiplayer game (send inputs, not state) requires that the same inputs
produce bit-identical states on every machine. Sources of divergence, from
easiest to hardest to control:

- **RNG.** `std::mt19937`'s sequence is specified exactly (the standard
  even fixes the 10 000th output of a default-seeded engine); the
  *distributions* are not, so `std::uniform_int_distribution` may map the
  same engine output to different values on libstdc++, libc++ and MSVC.
  Replay code maps engine output itself (`rng() % W`, accepting the tiny
  bias, or rejection sampling).
- **Iteration order.** Unordered containers keyed by pointers, thread
  completion order, and allocation addresses.
- **Floating point.** IEEE-754 is deterministic per operation, but `a + b +
  c` is not associative, so any change of evaluation order (different
  chunking of a parallel reduction, `-ffast-math` reassociation, FMA
  contraction with `-ffp-contract=fast`, different `libm`) changes the bits.

**Divergence grows.** A game simulation is a nonlinear dynamical system;
a one-ulp difference in a position is amplified at the system's Lyapunov
rate, and a collision that happens on one machine and not on the other
splits the histories outright. Hence the engineering practice: hash the
state every frame and compare, so a desync is caught *at the frame it
happens*, not minutes later.

### Worked example

```cpp
/* The mini game's rules as a pure step function of (state, input, rng). */
void step(GameState& s, char key, std::size_t frame, std::mt19937& rng);
std::vector<std::uint64_t> replay(const std::string& input, unsigned seed);   // FNV-1a per frame
```

```text
== Chapter 15: determinism and replays ==
    default-seeded mt19937, 10000th output = 4123659995 (value fixed by the C++ standard)
    replay twice: 26 per-frame hashes identical: yes; flip one input at frame 6: hashes diverge from frame 6
    sum of 2^20 floats: serial 52321624.0, 4-chunk 52345312.0 (exact 52364160.9): lockstep peers must agree on the ORDER, not just the data
```

The two float sums differ from each other and from the exact value. The
4-chunk sum is closer because each running sum stays 4× smaller, so each
addition rounds less; taken to its limit, pairwise summation grows the
error as O(log n) instead of a serial sum's O(n).

The whole program ends:

```text
70/70 checks passed
ALL THEORY EXAMPLES PASSED
sanitized theory run (ASan+UBSan): CLEAN
```

### Exercises

1. Replace the hash with a full state dump on mismatch and write the tool
   that prints the first differing field.
2. Make the float sum order-independent: either integer fixed point or a
   fixed reduction tree. Which one also survives a different thread count?
3. Explain why `-ffast-math` can break a replay even on a single machine
   (hint: two builds, one function).

<details><summary>Hints</summary>

1. Serialize `GameState` canonically (sorted, fixed-width); diff the two
   serializations.
2. Fixed point (integer addition is associative). A fixed tree survives
   only if the tree shape does not depend on the thread count.
3. The compiler may vectorize and reassociate a loop differently when it
   is inlined into a different caller, so the same source produces
   different bits in two contexts.

</details>

### Test sketch

```cpp
TEST(Replay, BitIdentical) { ASSERT_EQ(replay(script, 42), replay(script, 42)); }
TEST(Replay, DesyncDetectedAtFrame) { ASSERT_EQ(first_mismatch(replay(s, 42), replay(flip(s, 5), 42)), 5); }
TEST(Rng, StandardSequence) { std::mt19937 g; g.discard(9999); ASSERT_EQ(g(), 4123659995u); }
```

---

## Further reading

- Glenn Fiedler, *Fix Your Timestep!* (2004, article) — the accumulator
  loop and render interpolation.
- Ernst Hairer, Christian Lubich, Gerhard Wanner, *Geometric Numerical
  Integration*, 2nd ed. (2006) — symplectic methods, backward error
  analysis, modified Hamiltonians.
- Christer Ericson, *Real-Time Collision Detection* (2004) — SAT, GJK,
  Minkowski sums, continuous collision.
- Elmer Gilbert, Daniel Johnson, S. Sathiya Keerthi, *A Fast Procedure for
  Computing the Distance Between Complex Objects in Three-Dimensional
  Space*, IEEE Journal of Robotics and Automation (1988) — GJK.
- Gino van den Bergen, *Collision Detection in Interactive 3D Environments*
  (2003).
- Ken Shoemake, *Animating Rotation with Quaternion Curves*, SIGGRAPH
  (1985) — slerp.
- J. J. Sakurai and Jim Napolitano, *Modern Quantum Mechanics*, 2nd ed.
  (2011) — SU(2), spin-1/2 rotations and the 2π sign.
- Jason Gregory, *Game Engine Architecture*, 3rd ed. (2018).
- Robert Nystrom, *Game Programming Patterns* (2014) — game loop, observer,
  event queue, component.
- Erich Gamma, Richard Helm, Ralph Johnson, John Vlissides, *Design
  Patterns* (1994) — observer, decorator, strategy.
- *Itanium C++ ABI* (CodeSourcery et al., 2001 onward) — object and vtable
  layout.
- Karel Driesen and Urs Hölzle, *The Direct Cost of Virtual Function Calls
  in C++*, OOPSLA (1996).
- Andrew Sutton, Bjarne Stroustrup, Gabriel Dos Reis, *Concepts Lite:
  Constraining Templates with Predicates*, WG21 N3580 (2013).
- Ulrich Drepper, *What Every Programmer Should Know About Memory* (2007).
- John Hennessy and David Patterson, *Computer Architecture: A Quantitative
  Approach*, 6th ed. (2017).
- Samuel Williams, Andrew Waterman, David Patterson, *Roofline: An
  Insightful Visual Performance Model for Multicore Architectures*, CACM
  (2009).
- Mike Acton, *Data-Oriented Design and C++*, CppCon (2014, talk).
- Peter Hart, Nils Nilsson, Bertram Raphael, *A Formal Basis for the
  Heuristic Determination of Minimum Cost Paths*, IEEE Transactions on
  Systems Science and Cybernetics (1968) — A*.
- Ira Pohl, *Heuristic Search Viewed as Path Finding in a Graph*,
  Artificial Intelligence (1970) — weighted A*.
- Jack Bresenham, *Algorithm for Computer Control of a Digital Plotter*,
  IBM Systems Journal (1965).
- Gene Amdahl, *Validity of the Single Processor Approach to Achieving
  Large Scale Computing Capabilities*, AFIPS (1967).
- Robert Blumofe and Charles Leiserson, *Scheduling Multithreaded
  Computations by Work Stealing*, JACM (1999); David Chase and Yossi Lev,
  *Dynamic Circular Work-Stealing Deque*, SPAA (2005).
- David Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys (1991).
- Paul Bettner and Mark Terrano, *1500 Archers on a 28.8: Network
  Programming in Age of Empires and Beyond*, GDC (2001) — deterministic
  lockstep.
