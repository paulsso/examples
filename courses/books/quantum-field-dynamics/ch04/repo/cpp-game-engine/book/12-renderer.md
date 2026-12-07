# Chapter 12 — The Renderer Abstraction

Every frame a game ends by turning its state into a picture. Positions,
health bars and the score become glyphs or pixels, and those reach a
screen. The code that does this is the *renderer*, and it is the part of
an engine that depends most on the platform: Windows has Direct3D, macOS
has Metal, Linux has OpenGL and Vulkan, a server has no screen at all, and
this course draws into a terminal. If gameplay code called any of these
directly, porting the game would mean rewriting the game. Engines avoid
that by putting a thin abstract interface between the game and the
platform, and every backend implements that interface.

This chapter builds that seam from the course's own code: the abstract
class `IRenderer`, its terminal backend `ConsoleRenderer`, the flipbook
`Animation`, and `draw_scene`, game code that knows only the interface.
After it you can design an interface with the right granularity, explain
what a call through it costs under the Itanium C++ ABI, write decorators
and test doubles, implement double buffering and time-driven animation,
derive Bresenham's line algorithm from the midpoint test and prove its
invariants, and explain aliasing as a sampling problem. It uses
[Chapter 4](04-templates-stl.md)'s `Grid<T>`, [Chapter 5](05-polymorphism.md)'s virtual dispatch,
[Chapter 6](06-move-semantics.md)'s move semantics and [Chapter 9](09-game-loop.md)'s time steps;
[Chapter 15](15-mini-game.md)'s mini game renders
through exactly this interface.

All examples come from `book/examples/ch12.cpp`, which includes the
course's `main.cpp` and checks every number quoted here. It runs under
AddressSanitizer and UndefinedBehaviorSanitizer; code that would have
undefined behaviour appears only in fragments that are never run. The
platform is x86-64 Linux with GCC 13.3, libstdc++ and the Itanium C++ ABI.

## 12.1 The Renderer as an Interface

This sub chapter reads the renderer as a contract: what it promises, how
the classes behind it are laid out, and what a call through it costs.

### 12.1.1 The IRenderer Contract

The interface is six pure virtual functions and a virtual destructor.

#### Game Code Never Names the Platform

The course declares the renderer as an abstract class:

```cpp
class IRenderer {
public:
    virtual ~IRenderer() = default;

    virtual void clear(char background) = 0;
    virtual void draw_glyph(int x, int y, char glyph) = 0;
    virtual void draw_text(int x, int y, const std::string& text) = 0;
    virtual void present() = 0;

    virtual int width() const = 0;
    virtual int height() const = 0;
};
```

The `= 0` makes a function *pure virtual*: it has no implementation in
`IRenderer`, and any class that is to be instantiated must override it.
Game code receives an `IRenderer&` and draws through it:

```cpp
static void draw_scene(IRenderer& renderer, int hero_x, char hero_glyph)
{
    renderer.clear(' ');
    for (int x = 0; x < renderer.width(); x++) {
        renderer.draw_glyph(x, renderer.height() - 1, '=');    /* ground */
    }
    renderer.draw_glyph(3, renderer.height() - 2, 'T');        /* a tree */
    renderer.draw_glyph(hero_x, renderer.height() - 2, hero_glyph);
    renderer.draw_text(0, 0, "score: 120");
    renderer.present();
}
```

Nothing in `draw_scene` mentions a terminal, a window or a GPU. The same
function compiles unchanged against an OpenGL backend, a Metal backend or
the test doubles of [§12.2](12-renderer.md#122-decorators-and-test-doubles).
The analogy is a wall socket. A lamp does not know whether the electricity
comes from a coal plant or a solar panel; it only knows the shape of the
plug and the voltage. `IRenderer` is the socket's shape, and each backend
is a power plant behind the wall.

In C (the C book, §12.5.1) the same seam is a struct of function pointers that
every backend fills in, plus a `void *` for the backend's state. C++
generates exactly that structure for you, the *vtable*, and type-checks
every slot; [§12.1.2](12-renderer.md#1212-what-an-indirect-draw-call-costs)
looks at it in memory.

**Example 12.1** (draw_scene through an IRenderer&). The course's
`demo_renderer` binds a 20 × 5 `ConsoleRenderer` to an `IRenderer&` and
calls `draw_scene` for three frames while the hero walks right by three
cells per frame and its glyph cycles through `| / - \`:

```text
--- Example 12.1: draw_scene through an IRenderer&
frame 1:
+----------------------+
| score: 120           |
|                      |
|                      |
|    T    |            |
| ==================== |
+----------------------+
frame 2:
+----------------------+
| score: 120           |
|                      |
|                      |
|    T       /         |
| ==================== |
+----------------------+
frame 3:
+----------------------+
| score: 120           |
|                      |
|                      |
|    T          -      |
| ==================== |
+----------------------+
same draw_scene() would run on an OpenGL/SDL backend implementing IRenderer
```

The hero stands at x = 8, 11 and 14 on row 3 (rows count from 0 at the
top), the tree at x = 3, and the ground fills row 4. Each border line is
24 characters: 20 cells plus `"| "` and `" |"`.

#### An Abstract Class With a Virtual Destructor

Three rules of the language stand behind the declaration.

First, a class with at least one pure virtual function is *abstract*
(C++20 [class.abstract]): no object of it can be created except as a
base-class subobject, though pointers and references to it are fine.
There is no "renderer in general", only particular backends.

Second, the destructor is virtual, because backends are owned through
base pointers: `std::unique_ptr<IRenderer> r = std::make_unique<ConsoleRenderer>(20, 5);`
eventually runs `delete` on an `IRenderer*` whose dynamic type is
`ConsoleRenderer`. If the static type differs from the dynamic type, the
static type must have a virtual destructor, *or the behaviour is
undefined* (C++20 [expr.delete]). With it, the call goes through the
vtable to `~ConsoleRenderer`, which frees the framebuffer.

Third, `ConsoleRenderer` is `final` (C++20 [class.pre]): nothing may
derive from it. Each override says `override` (C++20 [class.virtual]), so
the compiler rejects a function that was meant to override but doesn't,
such as `void present() const` against a non-`const` `present()`. In C
the same mistake, a function pointer of the wrong type in the table,
compiles with a cast and fails at run time.

**Example 12.2** (An abstract class with a virtual destructor). The type
traits of `<type_traits>` turn these rules into checkable facts, `sizeof`
shows the layout, and a `unique_ptr<IRenderer>` creates and destroys a
backend:

```text
--- Example 12.2: An abstract class with a virtual destructor
is_abstract<IRenderer>             1
has_virtual_destructor<IRenderer>  1
is_final<ConsoleRenderer>          1
sizeof(IRenderer)        8  (one vptr)
sizeof(Grid<char>)       32  (int, int, std::vector<char>)
sizeof(ConsoleRenderer)  40  (vptr + Grid<char>)
unique_ptr<IRenderer> owns a 20x5 ConsoleRenderer
```

An `IRenderer` has no data members, but it is *polymorphic*, so under the
Itanium ABI every object of it starts with a hidden *vptr*: an 8-byte
pointer to the class's vtable. `Grid<char>` is two `int`s (4 + 4 bytes)
and a `std::vector<char>`, which libstdc++ implements as three pointers
(begin, end, end of capacity), so 32 bytes. `ConsoleRenderer` is the vptr
followed by the grid: 40 bytes. The cells live on the heap, and
LeakSanitizer confirms that `r.reset()` frees them.

#### Clipping Is Part of the Contract

What should `draw_glyph(25, 2, '@')` do on a 20-cell-wide renderer? The
contract could forbid it (a precondition), report an error, or silently
drop what falls outside, which is called *clipping*. Renderers clip,
because objects move off-screen all the time and checking every draw in
game code would be tedious and slow. The course clips in the backend:

```cpp
void draw_glyph(int x, int y, char glyph) override
{
    if (framebuffer_.in_bounds(x, y)) {     /* clip off-screen draws */
        framebuffer_.at(x, y) = glyph;
    }
}
```

`Grid<char>::at` does no bounds check of its own (it indexes the vector
with `operator[]` at `y · width + x`), so without the `in_bounds` test an
off-screen draw would either wrap into a neighbouring row (an `x` past the
right edge lands at the start of the next row) and silently overwrite a
visible cell, or, above the first row or below the last, write outside the
buffer: undefined behaviour, reported by AddressSanitizer as a heap buffer
overflow. `draw_text` clips as well: it skips a row outside the buffer
and writes only the glyphs that land on screen.

**Example 12.3** (Clipping is part of the contract). A 10 × 3 renderer
receives four glyphs just outside each edge, one at (0, 0), a text that
runs off the right edge and a text that starts left of it:

```cpp
r.clear('.');
r.draw_glyph(-1, 0, 'X');  r.draw_glyph(10, 0, 'X');
r.draw_glyph(0, -1, 'X');  r.draw_glyph(0, 3, 'X');
r.draw_glyph(0, 0, '@');
r.draw_text(6, 1, "score: 120");
r.draw_text(-3, 2, "hello");
r.present();
```

```text
--- Example 12.3: Clipping is part of the contract
+------------+
| @......... |
| ......scor |
| lo........ |
+------------+
```

None of the `X`s appears and nothing crashes. Of `"score: 120"` only
`"scor"` fits in columns 6 to 9. Of `"hello"`, the first three glyphs land
at x = −3, −2, −1 and are dropped, and `"lo"` lands at x = 0 and 1.

The course's first version of `draw_text` left one hole. It was a loop of
`draw_glyph(x + static_cast<int>(i), y, text[i])` over the whole string,
and `x + static_cast<int>(i)` overflows for `x` near `INT_MAX`; signed
overflow is undefined behaviour (C++20 [expr.pre]). Exercise 12.3 asks
for the fix, which the course's `main.cpp` now uses.

#### Exercises

**Exercise 12.1.** Remove `virtual` from `~IRenderer` and keep
`std::unique_ptr<IRenderer> r = std::make_unique<ConsoleRenderer>(20, 5);`.
What does the standard say happens when `r` is destroyed, and what would
you expect to observe under LeakSanitizer?

<details><summary>Answer</summary>

The `delete` inside `unique_ptr`'s destructor deletes a `ConsoleRenderer`
through an `IRenderer*`, and `IRenderer` no longer has a virtual
destructor, so the behaviour is undefined (C++20 [expr.delete]). In practice
GCC calls only `~IRenderer`, so `~Grid<char>` never runs and the 100-byte
cell vector leaks. A LeakSanitizer-only build (`-fsanitize=leak`) reports
the leak at exit. Under the book's AddressSanitizer build the run stops
earlier, at the `delete`, with a new-delete-type-mismatch report: the sized
`operator delete` receives 8 bytes for a 40-byte object.

</details>

**Exercise 12.2.** Suppose the framebuffer stored 16-bit glyphs,
`Grid<char16_t>`, to allow box-drawing characters. Predict
`sizeof(Grid<char16_t>)` and `sizeof` of the renderer.

<details><summary>Answer</summary>

Still 32 and 40. The grid object holds two `int`s and a `vector`, and a
vector is three pointers whatever its element type; only the heap block
doubles, to 200 bytes for 20 × 5 cells.

</details>

**Exercise 12.3.** Rewrite the first version of `ConsoleRenderer::draw_text`
(the loop over `draw_glyph` above) so that it has no signed overflow for
any `x` and does no work for glyphs that are clipped.

<details><summary>Answer</summary>

Compute the visible index range first, in a type wide enough for every
`int` plus every string length:

```cpp
void draw_text(int x, int y, const std::string& text) override
{
    if (y < 0 || y >= framebuffer_.height()) return;
    const long long first = std::max(0LL, -static_cast<long long>(x));
    const long long last = std::min(static_cast<long long>(text.size()),
                                    static_cast<long long>(framebuffer_.width()) - x);
    for (long long i = first; i < last; i++) {
        framebuffer_.at(static_cast<int>(x + i), y) = text[static_cast<std::size_t>(i)];
    }
}
```

Inside the loop `x + i` lies in `[0, width)`, so the conversion back to
`int` is exact. This is the course's current `draw_text`.

</details>

### 12.1.2 What an Indirect Draw Call Costs

Each call through the interface is an *indirect call*: its target is
loaded from memory at run time. This section finds the vtable slots,
reads GCC's code for such a call, and concludes that draw calls should be
coarse.

#### The Vtable Behind IRenderer

[§5.2.1](05-polymorphism.md#521-the-vptr-and-the-itanium-vtable) described the Itanium layout of a vtable. The vptr points at the
first function slot; just before it sit the *offset-to-top* (at byte −16)
and the pointer to the class's `type_info` (at byte −8). The slots follow
the declaration order of the virtual functions. A virtual destructor takes
two slots: the *complete-object destructor* (called D1 in the ABI), which
destroys the object, and the *deleting destructor* (D0), which destroys it
and then frees its storage, as `delete` through a base pointer requires.
For `IRenderer` that predicts:

    byte  0  ~IRenderer (D1)     byte 24  draw_glyph    byte 48  width
    byte  8  ~IRenderer (D0)     byte 32  draw_text     byte 56  height
    byte 16  clear               byte 40  present

Standard C++ cannot print a vtable, but the ABI also fixes how a
*pointer to member function* is represented (Itanium C++ ABI §2.3): two
words, `ptr` and `adj`, where for a virtual function `ptr` holds 1 plus
the byte offset of its slot. The odd value marks "look this up in the
vtable", since function addresses are even.

**Example 12.4** (The vtable slots behind IRenderer). The program copies
each `&IRenderer::f` into a pair of `std::ptrdiff_t` with `std::memcpy`.
A pointer to member is a scalar type, so copying its bytes is well
defined; what the bytes mean is the ABI's business, not the standard's.

```cpp
struct Ptmf { std::ptrdiff_t ptr, adj; };
auto slot = [](auto pm) {
    Ptmf p;
    std::memcpy(&p, &pm, sizeof p);
    return p.ptr - 1;
};
```

```text
--- Example 12.4: The vtable slots behind IRenderer
sizeof(void (IRenderer::*)()) = 16
clear      vtable byte offset 16  (slot 2)
draw_glyph vtable byte offset 24  (slot 3)
draw_text  vtable byte offset 32  (slot 4)
present    vtable byte offset 40  (slot 5)
width      vtable byte offset 48  (slot 6)
height     vtable byte offset 56  (slot 7)
```

Every offset matches the prediction: slots 0 and 1 are the two
destructors, and the six drawing functions follow in declaration order.
This is also why adding a virtual function in the *middle* of an
interface is a binary-compatibility break. Every slot after it moves, and
a backend compiled against the old header calls the wrong function.

GCC 13.3 at `-O2` turns a call `r.draw_glyph(1, 2, 'x')` through an
`IRenderer&` into this (excerpt):

```asm
_Z7viaBaseR9IRenderer:
        movq    (%rdi), %rax                              # load the vptr
        leaq    _ZN15ConsoleRenderer10draw_glyphEiic(%rip), %rdx
        movq    24(%rax), %rax                            # load slot 3 (byte 24)
        cmpq    %rdx, %rax                                # is it ConsoleRenderer's?
        jne     .L1135                                    # no: indirect call
        ...                                               # yes: inlined body
```

That is the *speculative devirtualization* of [§5.3.2](05-polymorphism.md#532-devirtualization): `ConsoleRenderer`
is the only override GCC can see in this translation unit, so it guesses
it and inlines the body behind a comparison. The
same call through a `ConsoleRenderer&` needs no guess, because the class
is `final`: the dynamic type must be exactly `ConsoleRenderer`. The
compiler inlines the bounds check and the store, `movb $120, 1(%rdx,%rax,2)`
(write `'x'` at `data + 2·width + 1`), with no call at all.

#### Coarse Calls and Their Count

The direct cost of a virtual call is two loads and an indirect branch, a
few nanoseconds at worst ([§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured about 9 ns for a
mispredicted one). The larger cost is that the optimizer cannot see
through an unresolved call, so it cannot inline, hoist or vectorize
across it: the call is a wall the optimizer cannot look over.

The answer is to make each call do a lot of work. If drawing a sprite
costs one call, the overhead vanishes next to the sprite's pixels; if
drawing a *pixel* costs one call, the overhead is the program. Graphics
APIs work this way: a *draw call* submits a batch of triangles sharing
one state (texture, shader, blend mode), and engines sort their draw
lists by state, which also keeps the branch predictor right, as
[§5.3.3](05-polymorphism.md#533-indirect-branch-prediction) measured.

**Example 12.5** (Fine versus coarse draw calls). A counting decorator,
introduced properly in
[§12.2.1](12-renderer.md#1221-the-decorator-pattern), counts calls for
three ways of drawing:

```cpp
for (std::size_t i = 0; i < msg.size(); ++i) per_glyph.draw_glyph(30 + int(i), 12, msg[i]);
per_text.draw_text(30, 12, msg);
for (int y = 0; y < 25; ++y)
    for (int x = 0; x < 80; ++x) per_cell.draw_glyph(x, y, ' ');
```

```text
--- Example 12.5: Fine versus coarse draw calls
15-character message: 15 draw_glyph calls, or 1 draw_text call
80x25 screen cell by cell: 2000 calls per frame, 120000 per second at 60 Hz
```

`draw_text` is the coarse call: one indirect call per string, after which
`ConsoleRenderer` writes the glyphs into its framebuffer with plain stores.
Redrawing an 80 × 25 terminal cell by cell costs 2,000 virtual calls per
frame, 120,000 per second; one `draw_text` per row would cost 25 per frame.

#### Exercises

**Exercise 12.4.** Predict how many calls of each kind `draw_scene` makes
through its `IRenderer&` on a 40 × 10 renderer, and the total. (Look at
how often each loop condition and argument is evaluated.)

<details><summary>Answer</summary>

The `for` condition calls `width()` once per test: 40 times true and once
false, 41 calls. `height()` is called in each of the 40 ground draws and
for the tree and the hero: 42. `draw_glyph` is called 40 + 2 = 42 times;
`clear`, `draw_text` and `present` once each. Total
41 + 42 + 42 + 3 = 128. (For the 20 × 5 renderer of Example 12.6 the
total is 68.)

</details>

**Exercise 12.5.** A later version adds
`virtual void draw_rect(int x, int y, int w, int h, char c) = 0;` after
`height()`. At which vtable byte offset does it land? What breaks if it
is added between `clear` and `draw_glyph` instead, and the game is
relinked against a backend library compiled with the old header?

<details><summary>Answer</summary>

At the end it takes slot 8, byte offset 16 + 8 · 6 = 64. Inserted after
`clear`, it takes byte 24 and moves `draw_glyph` through `height` down by
8 bytes. The game, compiled with the new header, calls `draw_glyph`
through byte 32, but the old backend's vtable has `draw_text` there: the
call reaches the wrong function with the wrong arguments. Nothing at
link time detects this; it is an ABI break.

</details>

**Exercise 12.6.** Why can't the compiler hoist `renderer.width()` out of
the loop in `draw_scene` and call it once? Rewrite the loop so it calls
`width()` and `height()` once each.

<details><summary>Answer</summary>

The compiler cannot prove that the unknown target has no side effects
and returns the same value each time; a counting decorator (Example 12.6)
would observe the difference. We may hoist by hand, because the contract
says the size doesn't change during a frame:

```cpp
const int w = renderer.width(), h = renderer.height();
for (int x = 0; x < w; x++) renderer.draw_glyph(x, h - 1, '=');
```

</details>

## 12.2 Decorators and Test Doubles

The seam that makes backends swappable makes two more things almost
free: classes that wrap another renderer to add behaviour, and classes
that stand in for the screen in tests and on servers.

### 12.2.1 The Decorator Pattern

A *decorator* has the same interface as the object it wraps and forwards
every call to it, doing something extra on the way (Gamma et al. 1994).
The analogy is a phone line with a call logger in the middle: both ends
talk as before, and the logger writes down every call.

#### Same Interface, Added Behaviour

The chapter's counting decorator wraps any `IRenderer` by reference:

```cpp
class CountingRenderer final : public IRenderer {
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void clear(char bg) override { ++clears; inner_.clear(bg); }
    void draw_glyph(int x, int y, char g) override { ++glyphs; inner_.draw_glyph(x, y, g); }
    void draw_text(int x, int y, const std::string& t) override { ++texts; inner_.draw_text(x, y, t); }
    void present() override { ++presents; inner_.present(); }
    int width() const override { ++widths; return inner_.width(); }
    int height() const override { ++heights; return inner_.height(); }
    long clears = 0, glyphs = 0, texts = 0, presents = 0;
    mutable long widths = 0, heights = 0;
private:
    IRenderer& inner_;
};
```

The counters of the `const` functions are `mutable`, so `const` member
functions may update them: counting is bookkeeping, not observable state,
the case `mutable` exists for. The decorator holds a *reference*: it
borrows the backend, which must outlive it (C++20 [basic.life]). A
reference member also deletes the implicit copy assignment
(C++20 [class.copy.assign]), since a reference cannot be reseated.

**Example 12.6** (A counting decorator around draw_scene). `draw_scene`
receives the decorator instead of the console. It cannot tell the
difference:

```cpp
ConsoleRenderer console(20, 5);
CountingRenderer counting(console);
draw_scene(counting, 8, '|');
```

```text
--- Example 12.6: A counting decorator around draw_scene
clear 1  draw_glyph 22  draw_text 1  present 1  width 21  height 22
virtual calls through the interface: 68
```

The frame costs 68 virtual calls, of which 43 only ask for the size: 21
`width()` calls from the loop condition and 22 `height()` calls from the
arguments. The decorator made a hidden cost visible without touching the
game or the backend, which is the first use of decorators in practice:
instrumentation.

#### What the Game Asked For Versus What the Backend Drew

A decorator sits *in front of* the backend's clipping, so it sees every
request, including those that draw nothing. That is what a profiler
wants: the difference between requests and visible results is wasted work.

**Example 12.7** (What the game asked for versus what the backend drew).
A 16 × 6 framebuffer receives three lines through the counting
decorator, drawn with the line routine of
[§12.4.1](12-renderer.md#1241-lines-on-an-integer-grid):

```cpp
r.clear('.');
draw_line(r, 0, 0, 15, 5, '*');
draw_line(r, 0, 5, 15, 5, '=');
draw_line(r, 20, 0, 30, 3, '#');   /* entirely off-screen */
r.present();
```

```text
--- Example 12.7: What the game asked for versus what the backend drew
+------------------+
| **.............. |
| ..***........... |
| .....***........ |
| ........***..... |
| ...........***.. |
| ================ |
+------------------+
draw_glyph calls seen by the decorator: 43 (visible 32, clipped 11)
cells showing '*': 14, cells showing '=': 16
```

Each line costs `max(|dx|, |dy|) + 1` calls
([§12.4.1](12-renderer.md#1241-lines-on-an-integer-grid) proves it):
16 + 16 + 11 = 43. The third line's 11 calls are clipped, so the backend
draws 32 cells. The picture shows only 30 marked cells, because the
diagonal's last two pixels, (14, 5) and (15, 5), were overwritten by the
`=` row drawn after it. The decorator sees what the game asked for, the
backend draws what is visible, and the screen shows what survived.

#### Stacking Decorators

A decorator is itself an `IRenderer`, so decorators stack, like filters
screwed onto a lens. A *camera* decorator subtracts a scroll offset from
every coordinate, mapping world coordinates to the screen.

```cpp
class CameraRenderer final : public IRenderer {
public:
    CameraRenderer(IRenderer& inner, int cam_x, int cam_y) : inner_(inner), cx_(cam_x), cy_(cam_y) {}
    void draw_glyph(int x, int y, char g) override { inner_.draw_glyph(x - cx_, y - cy_, g); }
    void draw_text(int x, int y, const std::string& t) override { inner_.draw_text(x - cx_, y - cy_, t); }
    /* clear, present, width, height forward unchanged */
    ...
};
```

**Example 12.8** (Stacking decorators: a camera inside a counter). The
chain is counter → camera → console, with the camera scrolled six cells
to the right:

```cpp
ConsoleRenderer console(20, 5);
CameraRenderer camera(console, 6, 0);
CountingRenderer counting(camera);
draw_scene(counting, 8, '|');
```

```text
--- Example 12.8: Stacking decorators: a camera inside a counter
+----------------------+
|  120                 |
|                      |
|                      |
|   |                  |
| ==============       |
+----------------------+
calls counted: 68 (the camera changes where, not how many)
```

Everything moved six cells left: the hero to x = 2, the tree to −3,
where it is clipped. The ground, drawn for world x = 0 to 19, now covers
screen x = −6 to 13, leaving six empty cells on the right. The camera has
exposed a real bug in the scene code: the ground should span the
*visible world range*, `cam_x` to `cam_x + width − 1`. The count is still
68. Order matters in a chain: a counter outside the camera sees world
coordinates, one inside sees screen coordinates.

#### Exercises

**Exercise 12.7.** Build the chain the other way round: camera → counter
→ console. How many calls does the counter record for `draw_scene`, and
which coordinates does it see?

<details><summary>Answer</summary>

Still 68, because the camera forwards every call one to one. The counter
now sees screen coordinates: the hero's `draw_glyph` arrives as
(2, 3, `'|'`), and the tree's as (−3, 3, `'T'`).

</details>

**Exercise 12.8.** Which of these compile, and why?
`CountingRenderer b = a;` and `b = a;`, where `a` and `b` are
`CountingRenderer`s.

<details><summary>Answer</summary>

The copy construction compiles: the implicit copy constructor copies the
counters and binds `b.inner_` to the same backend as `a.inner_`. The
assignment does not: a class with a reference member has its implicit
copy assignment operator defined as deleted (C++20 [class.copy.assign]),
since a reference cannot be made to refer to another object. The program
checks `is_copy_constructible` (1) and `is_copy_assignable` (0). If
assignment is wanted, hold an `IRenderer*` (or `std::reference_wrapper`)
instead.

</details>

**Exercise 12.9.** Write a `ClipStatsRenderer` decorator that counts how
many `draw_glyph` calls fall outside the inner renderer's bounds, without
changing what the inner renderer draws.

<details><summary>Hint</summary>

In `draw_glyph`, test `x < 0 || x >= inner_.width() || y < 0 || y >= inner_.height()`
and count, then forward unconditionally, so the backend's own clipping
rule still decides. For Example 12.7 the count is 11.

</details>

### 12.2.2 Recording, Golden and Null Renderers

A *test double* stands in for a real dependency in a test, like a crash
test dummy in a car. Three doubles of `IRenderer` cover most needs.

#### The Recording Renderer

A recording renderer turns every call into data. The test can then check
the calls themselves rather than their visible effect:

```cpp
class RecordingRenderer final : public IRenderer {
public:
    RecordingRenderer(int w, int h) : w_(w), h_(h) {}
    void clear(char bg) override { log.push_back(std::string("clear '") + bg + "'"); }
    void draw_glyph(int x, int y, char g) override
    {
        log.push_back("glyph " + std::to_string(x) + " " + std::to_string(y) + " '" + g + "'");
    }
    /* draw_text and present likewise; width() and height() return w_ and h_ */
    std::vector<std::string> log;
    ...
};
```

**Example 12.9** (A recording renderer). `draw_scene` on a 20 × 5
recording renderer:

```text
--- Example 12.9: A recording renderer
25 calls recorded; the first three and the last four:
  clear ' '
  glyph 0 4 '='
  glyph 1 4 '='
  ...
  glyph 3 3 'T'
  glyph 8 3 '|'
  text 0 0 "score: 120"
  present
```

The log has 25 entries: one clear, 22 glyphs, one text and one present.
It catches errors a picture hides: a tree drawn twice looks identical on
screen but gives 26 entries, and a wrong draw order shows even in frames
where the objects don't overlap.

#### Golden-Frame Tests

A *golden-frame test* renders a scene with the real backend and compares
the output byte for byte with a file a person once approved. The course's
`ConsoleRenderer` writes straight to `std::cout`; a better design would
take a `std::ostream&` in its constructor (*dependency injection*). The
program works around it with an RAII guard that redirects `std::cout`
into a string, using `basic_ios::rdbuf` (C++20 [basic.ios.members]):

```cpp
class CoutCapture {
public:
    CoutCapture() : old_(std::cout.rdbuf(buffer_.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(old_); }
    std::string str() const { return buffer_.str(); }
private:
    std::ostringstream buffer_;
    std::streambuf* old_;
};
```

The destructor restores `std::cout` even if drawing throws ([Chapter 2](02-classes-raii.md#221-scope-and-destructors)'s
RAII). Member order matters: `buffer_` is declared first, so it exists
when `old_`'s initializer uses it (C++20 [class.base.init]; [§2.3.1](02-classes-raii.md#231-members-in-declaration-order)).

**Example 12.10** (A golden-frame test). The golden frame is the
rendering of the hero at x = 8 with glyph `|`. A second rendering of the
same input is compared, then one with a changed glyph:

```text
--- Example 12.10: A golden-frame test
golden vs same input:    identical
golden vs changed glyph: row 3 column 8: expected '|', got '/'
golden frame: 175 bytes
```

The same input gives the same 175 bytes (seven lines of 24 characters
and a newline), and one changed glyph is located exactly. Golden tests
depend on this determinism: a timestamp on screen or an unseeded random
particle breaks every golden frame. Engines keep a test mode with a fixed
clock and fixed seeds, as [§15.2.2](15-mini-game.md#1522-random-numbers-you-can-replay) seeds the mini game's generator
with 42.

#### The Null Renderer

A *null renderer* does nothing and reports a fixed size: the null object
pattern, which replaces `if (renderer != nullptr)` checks with an object
that does nothing. Dedicated servers run the simulation with one, and
logic tests and simulation benchmarks use one to leave drawing out.

**Example 12.11** (A null renderer for a headless server). The same
simulation runs 1,003 frames against a `NullRenderer` and against a
`ConsoleRenderer` whose output is captured:

```cpp
auto simulate = [](IRenderer& r, int frames) {
    Animation spin{ { '|', '/', '-', '\\' }, 0.1f, 0.0f, 0 };
    int hero_x = 0;
    for (int f = 0; f < frames; ++f) {
        hero_x = (hero_x + 1) % r.width();
        draw_scene(r, hero_x, spin.current());
        spin.update(0.1f);
    }
    return std::pair(hero_x, spin.index);
};
```

```text
--- Example 12.11: A null renderer for a headless server
after 1003 frames: headless hero_x 3, glyph index 3, bytes printed 0
after 1003 frames: console  hero_x 3, glyph index 3, bytes printed 175525
```

The states agree (1003 mod 20 = 3, 1003 mod 4 = 3); only the console
printed 1,003 frames of 175 bytes. The rule behind this: *rendering reads
game state and never writes it*. A renderer that advanced an animation
inside `present` would make server and clients drift apart.

#### Exercises

**Exercise 12.10.** Write a golden test for `draw_scene` that compares the
*recorded call log* instead of the presented frame. Name one change that
the log test catches and the frame test does not, and one change the
frame test catches and the log test does not.

<details><summary>Hint</summary>

Record `(x, y, glyph)` triples, compare against a checked-in file, and
print both versions side by side on a mismatch. Drawing the tree twice
changes only the log; changing `present`'s border changes only the
frame. One tests the game's requests, the other the backend's output.

</details>

**Exercise 12.11.** How many bytes does `present()` write for a W × H
`ConsoleRenderer`? Evaluate it for 80 × 25.

<details><summary>Answer</summary>

Each of the H cell rows is `"| "` + W cells + `" |"` + newline, W + 5
bytes, and each of the two border lines is `"+"` + (W + 2) dashes + `"+"`
+ newline, also W + 5. Total (H + 2)(W + 5), which is 7 · 25 = 175 for
20 × 5 and 27 · 85 = 2,295 for 80 × 25.

</details>

## 12.3 Framebuffers, Buffering and Animation

This sub chapter opens the framebuffer: how cells are stored, how a
frame is built and published, and how animation chooses a glyph from
elapsed time.

### 12.3.1 The Framebuffer

A *framebuffer* is an array holding one value per screen cell or pixel:
colours on a GPU, characters in the course.

#### A Framebuffer Is a Grid

`ConsoleRenderer` stores its cells in the `Grid<char>` of [§4.2.1](04-templates-stl.md#421-grid-one-flat-vector): one
`std::vector<char>` of `width · height` elements, in *row-major* order,
the same layout as the C book's matrices (the C book, §4.1.2). Cell (x, y)
lives at index `y · width + x`. Moving one cell right moves one element;
moving one row down moves `width` elements.

**Example 12.12** (The framebuffer is a row-major Grid<char>). The program
measures element distances inside a 20 × 5 grid by subtracting the
addresses that `at` returns (differences of pointers into one array are
well defined; the addresses themselves are never printed):

```text
--- Example 12.12: The framebuffer is a row-major Grid<char>
cells: 100, bytes of glyph storage: 100
(3,3) is element 63 = 3*20 + 3; (19,4) is element 99
one row down is 20 elements away; one column right is 1
```

Row-major order is also the order in which `present()` reads cells and a
monitor scans out pixels, so loops in that order touch memory
sequentially, which caches and prefetchers reward ([§7.1.1](07-memory-performance.md#711-caches-and-cache-lines)).

#### Clear, Draw, Present

Every frame follows the same three steps: *clear* the buffer to the
background, *draw* everything visible, *present* the result. Clearing is
easy to forget, because the first frame looks right without it.

**Example 12.13** (Forgetting to clear leaves trails). Three frames draw
a moving `@` without clearing in between; then the last frame is drawn
again after a clear:

```text
--- Example 12.13: Forgetting to clear leaves trails
without clear():
+----------------------+
| .................... |
| ........@..@..@..... |
| .................... |
+----------------------+
with clear() before the last frame:
+----------------------+
| .................... |
| ..............@..... |
| .................... |
+----------------------+
```

Without `clear()` the object smears across the screen, the "hall of
mirrors" familiar from old games whose sky did not cover the screen.
Engines that skip the clear because a full-screen background is drawn
anyway are relying on a precondition, and this is what breaks it.

#### Exercises

**Exercise 12.12.** At which element of the cell vector does (7, 2) live
in a 20-wide grid? Give the general formula and say what changes for a
column-major layout.

<details><summary>Answer</summary>

`y · width + x = 2 · 20 + 7 = 47`. In column-major order it would be
`x · height + y`, and walking a row would jump `height` elements per step.

</details>

**Exercise 12.13.** `ConsoleRenderer::clear` loops `y` outside and `x`
inside. Would swapping the loops change the result? Would it change the
speed for a 1920 × 1080 buffer of 4-byte pixels?

<details><summary>Answer</summary>

The result is the same, since every cell gets the same value. The speed
changes: with `x` outside, consecutive writes are `width · 4 = 7,680`
bytes apart, each touches a different cache line, and the prefetcher
sees large strides. The row-major loop writes sequentially, and the
compiler can turn it into a `memset`. (Better still: `std::fill` over the
whole vector.)

</details>

### 12.3.2 Double Buffering as a Consistency Protocol

Drawing takes time, and the display reads the framebuffer on its own
schedule. *Double buffering* keeps it from seeing a frame in progress.

#### What a Viewer Sees Mid-Draw

A monitor does not show a frame all at once. It *scans out* the
framebuffer row by row, top to bottom, typically 60 times a second. If
the renderer is rewriting the same buffer at the same time, the rows
already scanned show the old frame and the rest the new one, or the other
way round: the image is *torn*.

**Example 12.14** (A torn frame). Frame A has a vertical pillar at
x = 5, frame B at x = 8. There is only one buffer. The renderer has
written the first two rows of B when the scanout passes; the program
simulates the interleaving deterministically:

```text
--- Example 12.14: A torn frame
  ........#...
  ........#...
  .....#......
  .....#......
  .....#......
```

The pillar is broken in two: top from B, bottom from A. The problem is
one of *consistency*: a reader observes a data structure while a writer
is halfway through changing it, which databases solve with transactions.

#### Back Buffer, Front Buffer, Swap

The display reads the *front buffer*; the renderer draws into the *back
buffer*; `present()` exchanges them. If the exchange is a pointer swap,
the display only ever sees complete frames. Drawing is a transaction on a
private copy, and `present()` is the commit.

```cpp
class DoubleBufferedRenderer final : public IRenderer {
public:
    void draw_glyph(int x, int y, char g) override
    {
        if (back_.in_bounds(x, y)) back_.at(x, y) = g;
    }
    void present() override
    {
        using std::swap;
        swap(front_, back_); /* O(1): exchanges the two vectors' buffers */
        ++frames_presented;
    }
    ...
private:
    Grid<char> front_;
    Grid<char> back_;
};
```

`Grid<char>` follows the rule of zero ([§6.2.2](06-move-semantics.md#622-what-the-compiler-declares-for-you)), so `std::swap` uses
its implicit moves, which transfer the vectors' pointers and copy no
cells: constant time. With libstdc++ the element pointers survive, now
referring into the other `Grid` (Example 12.15 checks the addresses); the
standard guarantees this outright only for container `swap`
(C++20 [container.requirements.general]), which a `Grid::swap` calling
`cells_.swap` would use.

**Example 12.15** (Double buffering: draw to the back, swap on present).
The same two pillar frames are drawn row by row, and after every row the
program inspects the front buffer, as a scanout could at any moment:

```text
--- Example 12.15: Double buffering: draw to the back, swap on present
  front ........#...   back .....#......
  front ........#...   back .....#......
  front ........#...   back .....#......
  front ........#...   back .....#......
  front ........#...   back .....#......
frames presented 2, torn rows observed 0, buffers exchanged without copying: yes
```

No inspection saw a pillar in two places, and after two swaps each
`Grid` holds its original heap block again (the program compares element
addresses): the cells never moved, only ownership did.

Two precisions. First, double buffering removes *half-drawn* frames, but
not by itself tearing: a swap during scanout still shows two complete
frames split at a row. *VSync* delays the swap to the vertical blanking
interval between scanouts; *triple buffering* adds a spare buffer so the
renderer need not wait. Second, `ConsoleRenderer` implements only half
the protocol: one off-screen buffer, *copied* by `present()` to the
terminal, which is the front buffer. The copy is many small writes, so a
terminal can still show a partial frame (Exercise 12.15).

"Build aside, then publish in one step" recurs: copy-and-swap assignment
([§6.2.1](06-move-semantics.md#621-the-rule-of-five-in-vertexbuffer)) builds the new value in a temporary and swaps it in, and
[§10.2.2](10-events-input.md#1022-feedback-loops-and-the-unit-delay)'s double-buffered event queue swaps "incoming" and
"processing" queues, so events published during dispatch wait a frame.

#### Exercises

**Exercise 12.14.** A `DoubleBufferedRenderer` of 6 × 1 cells runs:
`clear('.')`, present, `clear('.')`, present, then *without any more
clears*: draw `A` at x = 1, present; draw `B` at x = 3, present; draw `C`
at x = 5, present. What does the front buffer show at the end?

<details><summary>Answer</summary>

`.A...C`. After each swap the back buffer holds the frame from *two*
presents ago, so `C` lands on the buffer holding `A`, while `B` went into
the other one. Double buffering needs a full redraw every frame.

</details>

**Exercise 12.15.** Make `ConsoleRenderer::present` closer to atomic for a
terminal viewer.

<details><summary>Hint</summary>

Build the whole frame in one `std::string` of (H + 2)(W + 5) bytes, then
issue one `std::cout.write` and one `flush`. The window for a partial
frame shrinks from one write per line to one per frame.

</details>

### 12.3.3 Flipbook Animation

The course's `Animation` cycles through glyphs like a flipbook. The
question is what decides *when* to turn the page.

#### Time, Not Frame Count

```cpp
struct Animation {
    std::vector<char> frames;
    float seconds_per_frame = 0.1f;
    float elapsed = 0.0f;
    std::size_t index = 0;

    void update(float dt)
    {
        if (frames.empty() || !(seconds_per_frame > 0.0f)) return;   /* nothing to animate */
        elapsed += dt;
        while (elapsed >= seconds_per_frame) {
            elapsed -= seconds_per_frame;
            index = (index + 1) % frames.size();
        }
    }
    char current() const { return frames.empty() ? ' ' : frames[index]; }
};
```

`update` receives the frame's *delta time* `dt` in seconds and advances
one glyph per full `seconds_per_frame` accumulated. "Advance every N
frames" would tie the animation to the frame rate, the same beginner
mistake as moving objects a fixed amount per frame instead of
`velocity · dt` ([§9.1.3](09-game-loop.md#913-variable-time-steps-and-their-failures)).

**Example 12.16** (Animation driven by time, not by frame count). One
second of animation at 10 glyphs per second, simulated at three frame
rates, against a version that advances every six frames (correct only at
60 frames per second):

```text
--- Example 12.16: Animation driven by time, not by frame count
fps   frames in 1 s   advances by time   advances by frame count
 30              30                 10                         5
 60              60                 10                        10
144             144                 10                        24
```

The time-driven animation advances ten times in one second at every rate.
The frame-counted one runs at half speed at 30 fps and 2.4 times too fast
at 144 fps, the refresh rate of many gaming monitors.

#### Long Frames and the While Loop

The `while` in `update` matters. If a frame takes longer than one
animation step (a loading hitch, a debugger breakpoint, a slow machine),
several glyphs must be skipped to stay in step with time.

**Example 12.17** (A long frame advances several animation frames).
One update of 0.35 s, with `while` and with `if`:

```text
--- Example 12.17: A long frame advances several animation frames
after one 0.35 s frame: index 3, glyph '\', leftover 0.050 s
with 'if' instead of 'while': index 1, leftover 0.250 s (behind by 2 frames)
```

With `while`, 0.35 s is three steps and 0.05 s carries over. With `if`,
the animation falls behind by 0.25 s and then hurries to catch up. This
is the fixed-time-step accumulator of [§9.2.1](09-game-loop.md#921-the-accumulator-loop), with the animation step
in place of the physics step. (With `seconds_per_frame == 0` the loop
would never end, which is one reason for the guard in the first line of
`update`; Exercise 12.17 shows the other.)

#### A Small Accumulator Is a Precise Accumulator

[§9.4.2](09-game-loop.md#942-float-clocks) showed that a `float` clock drifts: at large `t` the spacing
between representable `float` values is coarse, so every `t += dt` rounds,
and the errors pile up. `Animation` also uses `float`, yet it does not
drift noticeably, because `elapsed` never grows: the loop subtracts each
completed step, so it stays in `[0, 0.1)`. Below 0.125 the spacing of
`float` is at most 2⁻²⁷ s, so each addition rounds by at most
2⁻²⁸ ≈ 3.7 × 10⁻⁹ s. The subtraction `elapsed − 0.1f` does not round at
all: its operands lie within a factor of two of each other, and by
Sterbenz's lemma such a difference is exactly representable. Over an hour
of 60 Hz frames, 216,000 additions, the rounding totals at most 0.8 ms,
under 1% of one animation step.

**Example 12.18** (The animation phase stays small, so float is enough).
One hour at 60 frames per second, counting animation advances and running
a naive `float` clock alongside:

```text
--- Example 12.18: The animation phase stays small, so float is enough
animation advances in one hour: 36000 (exact 36000)
a float clock t += 1/60 after one hour reads 3597.207 s (exact 3600 s)
float spacing for values in [0.0625, 0.125): 7.45e-09 s; in [2048, 4096): 0.000244 s
```

The animation makes exactly the 36,000 advances that 3,600 s at 10 per
second requires, while the clock, which spends the last part of the hour
with a spacing of 2⁻¹² s ≈ 0.24 ms, has lost almost three seconds. The
lesson generalizes. An accumulator that is regularly brought back to a
small range (a *phase accumulator*, in signal-processing terms) is
precise in `float`; an accumulator that grows without bound is not, and
needs integer ticks or `double`.

#### Exercises

**Exercise 12.16.** A fresh `Animation` with four glyphs and
`seconds_per_frame = 0.1f` receives `update(0.25f)` twice. Give `index`
after each call.

<details><summary>Answer</summary>

After the first call, 0.25 s holds two whole steps: index 2, leftover
0.05 s. The second call brings `elapsed` to 0.30 s, three more steps:
index 5 mod 4 = 1. (In `float` the leftover is 0.05 plus a rounding error
of order 10⁻⁹, which changes nothing here.)

</details>

**Exercise 12.17.** The course's first version of `Animation` had no
guard line in `update`, and its `current()` returned `frames[index]`.
Find the bug in it: a level designer creates
`Animation idle{ {}, 0.2f, 0.0f, 0 };` for an object without animation,
and the game calls `idle.update(dt)` every frame. Fix `Animation` so that
this is safe.

<details><summary>Answer</summary>

After 0.2 s the loop evaluates `(index + 1) % frames.size()` with size 0:
undefined behaviour (C++20 [expr.mul]); on x86-64 an integer division by
zero raises a hardware exception, which kills the process with SIGFPE. Return early from
`update` when `frames.empty()`, and give `current()` a defined result for
that case (a blank glyph), or make the class enforce a non-empty sequence
in a constructor. The course's `main.cpp` now does the first of these.

</details>

**Exercise 12.18.** Rewrite `Animation` to keep time in integer
microseconds. What does the change buy, given Example 12.18?

<details><summary>Hint</summary>

Store `std::int64_t elapsed_us` and `std::int64_t step_us = 100000`, and
convert `dt` once per frame (or better, receive integer ticks from the
game loop). Arithmetic is then exact, so animations on different machines
agree to the tick, which matters for replays and lockstep networking. As
Example 12.18 shows, it buys little precision for a single animation; its
value is exact reproducibility.

</details>

## 12.4 Rasterization as Sampling

Every drawing call so far placed glyphs at integer cells. Real scenes
contain continuous shapes, lines, triangles and circles with real-valued
endpoints, and *rasterization* decides which cells of the grid represent
them. The right way to think about it is as sampling: the framebuffer
samples a continuous picture at the points of an integer grid, just as
[§9.3](09-game-loop.md#93-rendering-is-sampling)'s display samples a continuous trajectory at the frame times.

### 12.4.1 Lines on an Integer Grid

The simplest continuous object is a line segment. This section shows why
the obvious method fails, derives Bresenham's algorithm (Bresenham 1965)
from a sign test, and proves what it guarantees.

#### Sampling a Continuous Line

Take the segment from (x₀, y₀) to (x₁, y₁) with `dx = x₁ − x₀` and
`dy = y₁ − y₀`. The obvious rasterizer steps `x` from x₀ to x₁ and lights
the cell nearest to the ideal `y = y₀ + (dy/dx)(x − x₀)` in each column.
For a shallow line, `|dy| ≤ |dx|` (an *x-major* line), that is correct:
every column gets exactly one pixel, and consecutive pixels touch. For a
steep line it fails, because there are more rows than columns to fill.

**Example 12.19** (Stepping x and rounding y leaves gaps on steep lines).

```text
--- Example 12.19: Stepping x and rounding y leaves gaps on steep lines
(0,0)-(7,2) 8 pixels: (0,0) (1,0) (2,1) (3,1) (4,1) (5,1) (6,2) (7,2)
(0,0)-(2,7) 3 pixels: (0,0) (1,4) (2,7)
8-connected: yes / no
```

A pixel set is *8-connected* if each pixel touches the next one by an edge
or a corner. The steep line got three disconnected dots. The cure is to
step along the *major axis*, the one with the larger extent, and choose the
minor coordinate in each step; the line routine below does that and gives
the steep line its eight pixels. The rounding method also has a cost
problem: one floating-point multiplication and rounding per pixel, which
mattered greatly on 1960s plotters and still matters in hardware.

#### The Midpoint Test

Consider the first octant, `0 ≤ dy ≤ dx`, with the line starting at the
origin. Write the line as the zero set of the *implicit line function*

    F(x, y) = dy·x − dx·y

`F` is zero on the line, positive below it (y smaller than the line's
y), and negative above it, using y-up language. Suppose pixel (x, y) has
just been lit. In the next column the line can only continue to
(x + 1, y), the step called E, or to (x + 1, y + 1), the step NE (on a
y-down screen NE is drawn down-right). The two candidates are one pixel
apart, and the *midpoint* between them is M = (x + 1, y + ½). If the line
passes above M, NE is closer; if below, E is. So the decision is the sign
of `F(M)`. To stay in integers, define the decision variable

    d = 2·F(x + 1, y + ½) = 2dy·(x + 1) − dx·(2y + 1)

and choose NE when `d > 0`, E when `d ≤ 0`. At the start, x = y = 0,
`d = 2dy − dx`. After an E step x grows by one, so d grows by `2dy`. After
an NE step x and y both grow, so d grows by `2dy − 2dx`. The whole
algorithm is one comparison and one integer addition per pixel:

```cpp
int d = 2 * dy - dx, y = y0;
for (int x = x0; x <= x1; ++x) {
    plot(x, y);
    if (d > 0) { ++y; d += 2 * (dy - dx); }   /* NE */
    else       { d += 2 * dy; }               /* E  */
}
```

**Example 12.20** (The midpoint decision variable for (0,0)-(15,5)).
Here `dy = 5`, `dx = 15`, so `d` starts at 10 − 15 = −5, an E step adds
10 and an NE step adds −20:

```text
--- Example 12.20: The midpoint decision variable for (0,0)-(15,5)
 x:   0   1   2   3   4   5   6   7
 d:  -5   5 -15  -5   5 -15  -5   5
 y:   0   0   1   1   1   2   2   2
step: E   NE  E   E   NE  E   E
```

The program also recomputes `2F` at every midpoint from the formula,
independently of the increments, and they agree at every step. The
pattern E NE E repeats with period 3 because the slope is exactly 1/3.

#### Invariants and the All-Octant Routine

Why is the result good? Define the error at the lit pixel as
`e = 2F(x, y) = 2dx·(y* − y)`, where `y* = (dy/dx)·x` is the ideal line's
height in that column; so `e/(2dx)` is the vertical distance from the
pixel to the line. The decision variable is `d = e + 2dy − dx`. Claim:
`−dx < e ≤ dx` at every lit pixel, that is, every pixel lies within ½ of
the line, with exactly ½ allowed on one side. By induction: at the start
`e = 0`. In the next column the error before choosing is `e + 2dy`. If
NE is chosen then `d > 0`, i.e. `e + 2dy > dx`, and the new error
`e + 2dy − 2dx` is greater than `−dx`; it is at most `dx` because `e ≤ dx`
and `2dy ≤ 2dx`. If E is chosen then `e + 2dy ≤ dx`, and it is greater
than `−dx` because `e > −dx` and `dy ≥ 0`. It follows that d itself lies
strictly between `−2dx` and `2dx`, so on a machine with 32-bit `int` the
algorithm cannot overflow for any line that fits on a screen.

Two more properties are immediate. There is exactly one pixel per column,
so the line has `dx + 1 = max(|dx|, |dy|) + 1` pixels. And y changes by at
most one per step, so the pixels are 8-connected. The other seven octants
follow by symmetry: swap the roles of x and y for steep lines and step by
−1 where a difference is negative.

The course's theory code packs all eight octants into one loop with a
single error term that serves both axes:

```cpp
std::vector<std::pair<int, int>> line(int x0, int y0, int x1, int y1)
{
    std::vector<std::pair<int, int>> px;
    const int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
    const int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
    int err = dx + dy;
    for (;;) {
        px.push_back({ x0, y0 });
        if (x0 == x1 && y0 == y1) break;
        const int e2 = 2 * err;
        if (e2 >= dy) { err += dy; x0 += sx; }   /* step in x */
        if (e2 <= dx) { err += dx; y0 += sy; }   /* step in y (both: diagonal) */
    }
    return px;
}
```

**Example 12.21** (Bresenham's line in the framebuffer). The diagonal of
Example 12.7, drawn alone, and a comparison of the two routines over every
first-octant line in a 13 × 13 box:

```text
--- Example 12.21: Bresenham's line in the framebuffer
+------------------+
| **.............. |
| ..***........... |
| .....***........ |
| ........***..... |
| ...........***.. |
| ..............** |
+------------------+
pixels per row: 2 3 3 3 3 2
first-octant lines in a 13x13 box: 91
identical to the all-octant line(): 63 with E on a tie, 91 with NE on a tie
```

The staircase has runs of 2, 3, 3, 3, 3, 2 pixels: 16 pixels for a line
of slope 1/3 spread over 6 rows, the ends shortened because the line
starts and ends at pixel centres. The two routines agree on all 91 lines
once the midpoint version takes NE on a tie (`d >= 0`); with the textbook
`d > 0` they differ on exactly the 28 lines that contain a tie. A *tie* is
a column where the ideal line passes exactly through the midpoint, so
both candidates are at distance ½. From `d = 0`,
`2dy·(x + 1) = dx·(2y + 1)`: the right side is `dx` times an odd number
and the left side is even, so ties require an even `dx`. Ties are the
subject of the next section.

#### Exercises

**Exercise 12.19.** How many pixels does `line(3, -2, -5, 4)` produce, and
which axis is major?

<details><summary>Answer</summary>

`|dx| = 8`, `|dy| = 6`, so x is major and the line has
`max(8, 6) + 1 = 9` pixels, one per column from x = 3 down to x = −5.

</details>

**Exercise 12.20.** Derive the Bresenham update for the octant
`0 ≤ dy ≤ dx` from the midpoint test, and show that the error stays in a
half-open interval of width `2dx`. Which end is open depends on a choice;
which choice?

<details><summary>Answer</summary>

`d = 2dy − dx` initially; on an E step `d += 2dy`, on an NE step
`d += 2(dy − dx)`, as derived above. With E on a tie (`d > 0` for NE),
the scaled error `e = 2(dy·x − dx·y)` satisfies `−dx < e ≤ dx`; with NE on
a tie (`d >= 0`) it satisfies `−dx ≤ e < dx`, the interval `[−dx, dx)`
often quoted. The tie rule decides on which side a pixel at exactly ½ may
lie. The program checks the first version for every first-octant line up
to `dx = 30`, including that `e = dx` actually occurs, and that `d` stays
strictly inside `(−2dx, 2dx)`.

</details>

### 12.4.2 Ties, Seams and Aliasing

A rasterizer is judged by properties that hold for every input, not by a
few pictures. This section checks Bresenham's properties exhaustively,
shows the one property it lacks, symmetry, and what renderers do about
it, and ends with the general problem behind jagged edges.

#### Properties Checked Exhaustively

The claims of the previous section are universal statements about
integers, and for a bounded range they can be checked for *every* input.
Such a *property test* complements the proof, the way a measurement
complements a derivation.

**Example 12.22** (An exhaustive property test). All 625 lines from the
origin to every point of the square `[−12, 12]²`, drawn forwards and
backwards:

```text
--- Example 12.22: An exhaustive property test
625 lines: pixel count != max(|dx|,|dy|)+1: 0, gaps: 0, pixels > 0.5 from the ideal line: 0, a->b differs from b->a: 224
```

Every line has the right pixel count, no gaps, and no pixel more than ½
from the ideal line along the minor axis. But 224 of the 625 lines come
out differently when drawn from the other end.

#### Ties Are Broken by Direction

At a tie both candidate pixels are equally good, and the algorithm must
pick one. Bresenham's rule, "NE when `d ≥ 0`" or "NE when `d > 0`", is
expressed relative to the drawing direction, so reversing the direction
reverses the preference.

**Example 12.23** (A tie broken two ways). The line from (0, 0) to (4, 1)
has a tie at x = 2, where the ideal y is exactly ½. Cells drawn only
forwards show `a`, only backwards `b`, both `*`:

```text
--- Example 12.23: A tie broken two ways
(0,0)->(4,1):          (0,0) (1,0) (2,1) (3,1) (4,1)
(4,1)->(0,0) reversed: (0,0) (1,0) (2,0) (3,1) (4,1)
+-------+
| **b.. |
| ..a** |
+-------+
cells lit by the two directions together: 6 (one line needs 5)
```

Both versions are correct lines, each pixel within ½. But a renderer that
draws a polygon's shared edge once from each side, a→b for one polygon
and b→a for its neighbour, lights six cells where five belong, and in an
XOR or blending renderer the extra cell shows as a seam. The fix is a
direction-independent rule: *canonicalize* the endpoints, always
rasterizing from the lexicographically smaller one and reversing the
result if the caller wanted the other order.

**Example 12.24** (Canonical endpoints make lines symmetric). The
exhaustive test, repeated with `line_canonical`:

```text
--- Example 12.24: Canonical endpoints make lines symmetric
625 lines: pixel count != max(|dx|,|dy|)+1: 0, gaps: 0, pixels > 0.5 from the ideal line: 0, a->b differs from b->a: 0
```

Symmetry now holds, and nothing else was lost: canonicalization changes
only which candidate wins a tie, and at a tie both candidates are exactly
½ from the line.

#### Shared Edges and the Top-Left Rule

Triangles, the primitive of every GPU, have the same problem in a
different form. A triangle covers a pixel if the pixel's centre lies
inside, and "inside" is tested with three *edge functions*, the implicit
line function of each edge, all of which must be non-negative (Pineda
1988). When a pixel centre lies *exactly* on an edge shared by two
triangles, an inclusive test (`≥ 0`) gives it to both and an exclusive
test (`> 0`) to neither. Direct3D prescribes the *top-left rule*: a centre on an edge belongs to
the triangle only if that edge is a *top* edge (horizontal, with the
interior below) or a *left* edge. A shared edge is left (or top) for
exactly one of its two triangles, so the pixel goes to exactly one.
OpenGL demands the same exactly-once outcome without fixing the rule.

**Example 12.25** (Two triangles sharing an edge: the top-left rule). An
8 × 8 square of pixels is split along its diagonal into two triangles;
the eight pixel centres (k + ½, k + ½) lie exactly on the shared edge:

```text
--- Example 12.25: Two triangles sharing an edge: the top-left rule
inclusive (e >= 0)  drawn twice  8   never drawn  0   exactly once 56
exclusive (e > 0)   drawn twice  0   never drawn  8   exactly once 56
top-left rule       drawn twice  0   never drawn  0   exactly once 64
```

Inclusive overdraws the diagonal, which shows up as a bright seam when
triangles are blended; exclusive leaves a crack that lets the background
show through; the top-left rule draws every one of the 64 pixels exactly
once. It is the triangle version of canonical endpoints: a tie rule that
does not depend on which primitive is being drawn.

#### Aliasing and Supersampling

Hard-edged rasterization decides each pixel by testing one point, its
centre. Testing a single point per pixel is *point sampling*, and it
suffers from *aliasing*: detail finer than the sample spacing does not
disappear, it reappears disguised as something else. The staircase of
Example 12.21 is aliasing in space; jagged edges that crawl along a
slowly rotating line are aliasing in time.

**Example 12.26** (Point sampling makes a thin object flicker). An object
0.4 pixel wide moves right by 0.25 pixel per frame. Point sampling lights a
pixel if the object covers its centre; area sampling records the covered
fraction:

```text
--- Example 12.26: Point sampling makes a thin object flicker
frame:                0    1    2    3    4    5    6    7
pixels lit:           0    1    1    0    0    1    1    0
total coverage:    0.40 0.40 0.40 0.40 0.40 0.40 0.40 0.40
```

A steadily moving object blinks on and off with period 4 frames, a
pattern that is not in the scene at all. The coverage is constant.

*Antialiasing* fixes this the way any sampled system does: remove the
detail the grid cannot represent *before* sampling. This is a *prefilter*,
the same idea as the low-pass filter in front of an audio converter. For a
pixel that means using the average of the picture over the pixel's area
instead of its value at the centre. *Supersampling* estimates that
average by testing S × S points per pixel; coverage masks (MSAA) do the
same for edges only; Wu's line algorithm (Wu 1991) computes the coverage
of a line analytically, splitting each column's intensity between the two
nearest pixels.

**Example 12.27** (Supersampled coverage of a one-pixel-wide line). The
segment from (2, 2) to (17, 7), drawn as a stroke one pixel wide with
round ends, is sampled with 8 × 8 points per pixel; coverage is mapped to
the glyph ramp `" .:-=+*#%@"`. The exact area of the stroke is its length
`L = √250` times 1 plus the two half-discs, `π/4`:

```text
--- Example 12.27: Supersampled coverage of a one-pixel-wide line
+----------------------+
|                      |
|                      |
|   %*-                |
|    -*%*-             |
|       -*%*-          |
|          -*%*-       |
|             -*%*-    |
|                -*%   |
|                      |
|                      |
+----------------------+
area of the stroke L + pi/4 = 16.597
samples per pixel   sum of coverage   error
   16 ( 4x4 )               17.000    +2.4%
   64 ( 8x8 )               16.438    -1.0%
  256 (16x16)               16.750    +0.9%
 1024 (32x32)               16.574    -0.1%
```

The glyphs grade from `%` in the pixels the line crosses centrally to `-`
at its edges, instead of the all-or-nothing staircase. The summed coverage
converges to the stroke's area, but not smoothly: the error changes sign
at every step, and 16 × 16 barely improves on 8 × 8, because a regular
sample grid has its own aliasing against a line of slope 1/3. This is why production antialiasing uses rotated
or jittered sample patterns, which trade this structured error for less
visible noise.

#### Exercises

**Exercise 12.21.** Count, without drawing, the lines of Example 12.22
that contain a tie, and show that a line is direction-dependent exactly
when it contains a tie.

<details><summary>Answer</summary>

With major extent `M` and minor extent `m`, the ideal minor coordinate at
step `t` is `m·t/M`, and a tie means its fractional part is exactly ½:
`2m·t ≡ M (mod 2M)` for some `0 < t < M`. This needs `M` even. Counting
over the 625 endpoints gives 224, the asymmetry count. Without a tie,
every pixel is the unique nearest one in its column, whichever direction
is drawn, so the two directions agree; with a tie, the direction-relative
tie rule picks different pixels. The program checks the equivalence line
by line.

</details>

**Exercise 12.22.** Make `line(a, b)` symmetric by canonicalizing the
endpoints. Does the ½-pixel property survive?

<details><summary>Answer</summary>

Yes. Swap so that `(x0, y0) <= (x1, y1)` lexicographically, rasterize,
and reverse the pixel list if the endpoints were swapped. Canonicalization
only changes the choice at a tie, and a tie is exactly ½ from both
candidates (Example 12.24).

</details>

**Exercise 12.23.** In Example 12.26, the object moves 0.01 pixel per frame
instead and travels four pixels in 400 frames. How many pixels does point
sampling light per frame, on average? What does this say about point
sampling?

<details><summary>Answer</summary>

0.40, the object's width: each pixel centre is covered while the object
travels 0.4 pixel, 40 of every 100 frames. Averaged over time, point
sampling is unbiased, matching the coverage of 0.4. Its error is
not in the mean but in the distribution: the light comes in on/off bursts
instead of a steady 40% grey, which is the flicker of Example 12.26.

</details>

## Further reading

- J. E. Bresenham, *Algorithm for Computer Control of a Digital Plotter*,
  IBM Systems Journal, 1965.
- J. Pineda, *A Parallel Algorithm for Polygon Rasterization*, Computer
  Graphics (Proceedings of SIGGRAPH '88), 1988.
- X. Wu, *An Efficient Antialiasing Technique*, Computer Graphics
  (Proceedings of SIGGRAPH '91), 1991.
- J. F. Hughes, A. van Dam, M. McGuire, D. F. Sklar, J. D. Foley,
  S. K. Feiner and K. Akeley, *Computer Graphics: Principles and Practice*,
  3rd ed., Addison-Wesley, 2013.
- E. Gamma, R. Helm, R. Johnson and J. Vlissides, *Design Patterns:
  Elements of Reusable Object-Oriented Software*, Addison-Wesley, 1994.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
