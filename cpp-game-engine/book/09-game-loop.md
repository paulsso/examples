# Chapter 9 — The Game Loop and Timing

Every interactive program has a loop at its centre. A game runs its loop
sixty or more times a second whether or not a key was pressed, because
the world keeps moving: it is the engine's heartbeat. It
reads input, advances the simulation and draws a picture, against a clock
the program does not control: frames take 16 ms, then 34 ms, then 8 ms,
depending on the operating system, the graphics driver and everything
else the machine is doing. This chapter shows how to turn that irregular
stream of frame times into a simulation that is *deterministic* (the same
inputs give the same states, bit for bit) and a picture that moves
*smoothly*.

The industry's answer is the *fixed timestep with an accumulator*,
popularised by Fiedler (2004) in "Fix Your Timestep!" and implemented in
the course's `demo_game_loop`. It fits in five lines, with more in them
than first appears: the accumulator is a phase accumulator, drawing is a
sampling problem with a spectrum, a slow frame can start an unstable
feedback loop, and `float` clocks lose seconds per hour. This chapter
measures each.

After it you can use `std::chrono` with its exact conversion rules;
write a fixed-step loop that conserves time; explain and remove judder;
prevent the spiral of death; and test the loop with an injected clock.
It uses `lerp` from [§3.2.2](03-game-math.md#322-interpolation-clamping-and-angles)
and the templates of [Chapter 4](04-templates-stl.md); the integrator
inside the step is analysed fully in [§11.2](11-collision-physics.md#112-integrating-motion),
and the replays of [§15.4](15-mini-game.md#154-replays-lockstep-and-the-whole-engine)
rely on this chapter's determinism.

All examples come from `book/examples/ch09.cpp`, which includes
`main.cpp` and checks every number quoted here. Its time is simulated (a
`FakeClock` and integer *ticks*), so every output is reproducible. The
platform is x86-64 Linux, GCC 13.3, libstdc++, with IEEE 754 `float` and
`double`.

## 9.1 Clocks and the Variable-Step Loop

Before fixing the timestep we need the vocabulary: what a loop does in
each iteration, how C++ represents time, and what goes wrong when the
simulation advances by however long the last frame took.

### 9.1.1 The Shape of a Game Loop

This section describes the three phases of a frame and the clock that
measures it.

#### Input, Update, Render

A *frame* is one iteration of the game loop. In each frame the engine
does three things, in order:

1. **Process input.** Read keyboard, mouse and gamepad, and turn them
   into commands ("move right"); [§10.4](10-events-input.md#104-input)
   builds this layer.
2. **Update.** Advance the simulation (physics, AI, animation timers) by
   some amount of game time, using the commands.
3. **Render.** Draw the current state to the screen.

Input comes first so that the update can see it; render comes last so
that it shows the result. Think of a stop-motion animator who reads the
script, moves the puppets, and only then takes the photograph;
photographing first would leave every picture one move behind.

The simplest loop measures how long the previous frame took, calls it
`dt` (*delta time*), and advances the simulation by exactly that. This is
the *variable-step* loop.

**Example 9.1** (Input, update, render). A one-dimensional player moves
at 3 m/s while the D key is held. Three frames of 16, 17 and 17 ms run
the three phases; the key is up in the first frame, down in the others.

```cpp
v = (keys[f] == 'D') ? 3.0 : 0.0;          /* input  */
x += v * (frame_ms[f] / 1000.0);           /* update */
std::printf(... x ...);                    /* render */
```

```text
--- Example 9.1: Input, update, render
frame 1: input -  update dt = 16 ms, x = 0.000 m  render x = 0.000 m
frame 2: input D  update dt = 17 ms, x = 0.051 m  render x = 0.051 m
frame 3: input D  update dt = 17 ms, x = 0.102 m  render x = 0.102 m
```

Each render shows the state its own update produced, and the distance is
velocity times elapsed time, 3 m/s × 0.034 s = 0.102 m. Multiplying by
`dt` makes speed independent of frame rate, at least for constant
velocity; [§9.1.3](09-game-loop.md#913-variable-time-steps-and-their-failures)
shows where that breaks.

#### Measuring Frame Time

The course measures frame time with this class:

```cpp
class Clock {
public:
    Clock() : last_(std::chrono::steady_clock::now()) {}

    float restart()
    {
        auto now = std::chrono::steady_clock::now();
        std::chrono::duration<float> delta = now - last_;
        last_ = now;
        return delta.count();
    }

private:
    std::chrono::steady_clock::time_point last_;
};
```

`restart` returns the seconds since its previous call, like the lap
button of a stopwatch. It already follows the rule that
[§9.4.2](09-game-loop.md#942-float-clocks) justifies: absolute time stays
integer nanoseconds, and only *differences* become `float`.

A real clock makes tests unrepeatable, so the book's program uses a clock
it controls. `FakeClock` has every member the standard requires of a
clock (C++20 [time.clock.req]); its time is a `static inline` data member
(C++20 [class.static.data]) that the program advances by hand:

```cpp
struct FakeClock {
    using duration = std::chrono::nanoseconds;
    using rep = duration::rep;
    using period = duration::period;
    using time_point = std::chrono::time_point<FakeClock>;
    static constexpr bool is_steady = true;

    static time_point now() noexcept { return time_point{ duration{ now_ns } }; }
    static void advance(duration d) noexcept { now_ns += d.count(); }
    static inline rep now_ns = 0;
};
```

The program also generalises the course's `Clock` into `BasicClock<C>`,
identical except that `steady_clock` becomes the template parameter `C`.
This is *dependency injection* by template: the class does not decide
where time comes from; its user does.

**Example 9.2** (Frame deltas from a scripted clock). `FakeClock` is
advanced by the five frame times of the course's demo, with a
`restart()` after each.

```text
--- Example 9.2: Frame deltas from a scripted clock
frame time (ms): 16.000 34.000 8.000 25.000 41.000
sum = 124.000 ms; is_clock_v<FakeClock> = true
```

`std::chrono::is_clock_v` (C++20 [time.traits.is.clock]) confirms at
compile time that `FakeClock` meets the clock requirements. From a real
`steady_clock` the deltas would vary from run to run; here they are exact.

#### Exercises

**Exercise 9.1.** A programmer moves the render call to the top of the
loop body, before input and update. What changes for the player?

<details><summary>Answer</summary>

Every picture now shows the state from the end of the *previous* frame,
so the delay from pressing a key to seeing its effect grows by one frame
(16.7 ms at 60 Hz). Nothing else changes; the extra latency is the whole
cost, and players feel it without being able to name it.

</details>

**Exercise 9.2.** Which members must a class have for
`std::chrono::is_clock_v` to be true? Why is `now()` static?

<details><summary>Answer</summary>

The nested types `rep`, `period`, `duration` and `time_point`, the static
constant `is_steady`, and a static `now()`. A clock is a type, not an
object: `steady_clock::now()` reads one machine-wide clock, so there is
nothing per-object to store. Hence `FakeClock`'s static time, which tests
must reset.

</details>

### 9.1.2 std::chrono: Durations, Time Points and Clocks

C code passes time as a `double` or a `long` and hopes every caller
agrees on the unit; `<chrono>` puts the unit into the type.

#### Durations Are Typed Numbers

A *duration* (C++20 [time.duration]) is a class template
`std::chrono::duration<Rep, Period>`: a count of type `Rep` and a
compile-time ratio `Period` giving the seconds per count.
`std::chrono::nanoseconds` is `duration<int64_t, std::nano>` on our
platform. The object stores only the count; the unit lives in the type
and costs nothing at run time. As with units in physics, `3 m` and
`3000 mm` are the same length and `3 m + 2 s` is an error; `<chrono>`
makes the compiler check units.

Arithmetic on durations of different units converts both to their
*common type*, the coarsest unit that represents both exactly (C++20
[time.traits.specializations]). A conversion that can lose information
needs an explicit `duration_cast`, which truncates toward zero; `floor`,
`ceil` and `round` give the other rounding modes (C++20
[time.duration.cast]). A tick type for the game is one line:
`duration<long, std::ratio<1, 6000>>` counts sixths of a millisecond, in
which both 1/60 s and 1/50 s are whole numbers.

**Example 9.3** (Durations are typed numbers).

```cpp
const duration<double> sixtieth(1.0 / 60.0);
nanoseconds trunc = duration_cast<nanoseconds>(sixtieth);
nanoseconds rounded = round<nanoseconds>(sixtieth);
auto sum = milliseconds(16) + microseconds(667);   // type: microseconds
using tick = duration<long, std::ratio<1, 6000>>;
```

```text
--- Example 9.3: Durations are typed numbers
duration_cast<nanoseconds>(1/60 s) = 16666666 ns (truncates)
round<nanoseconds>(1/60 s)         = 16666667 ns
16ms + 667us = 16667 us (common type: microseconds)
tick = 1/6000 s: 60 Hz step = 100 ticks, 50 Hz frame = 120 ticks
sizeof(nanoseconds) = 8, rep is 64-bit signed
```

A sixtieth of a second is not a whole number of nanoseconds, so the
rounding modes disagree; the tick type has no such problem. A
`nanoseconds` is exactly as big as its count: the type safety is free.

#### Time Points and Clocks

A *time point* (C++20 [time.point]) is a duration measured from a clock's
*epoch*, the instant that clock calls zero. `time_point<Clock, Duration>`
carries the clock in its type. Time points and durations form an *affine
space*, the structure of points and vectors in [§3.3.1](03-game-math.md#331-making-translation-linear): the difference
of two points is a vector (a duration), a point plus a vector is a point,
and the sum of two points means nothing. "Tuesday plus Thursday" is not a
date; "Tuesday plus two days" is.

Implicit conversions are allowed only when they cannot lose information
(C++20 [time.duration.cons]): milliseconds convert to nanoseconds
implicitly, nanoseconds to milliseconds need a cast, and anything
converts to a floating-point duration. These rules can be tested without
writing a failing program, with `std::is_convertible_v` and with small
*concepts* ([§4.4.1](04-templates-stl.md#441-constraining-templates)) whose
*requires-expression* (C++20 [expr.prim.req]) is true
exactly when the expression inside would compile:

```cpp
template <class A, class B>
concept Addable = requires(A a, B b) { a + b; };
```

**Example 9.4** (Which conversions and operations compile).

```text
--- Example 9.4: Which conversions and operations compile
implicit milliseconds -> nanoseconds:      yes
implicit nanoseconds -> milliseconds:      no
implicit duration<double> -> nanoseconds:  no
implicit nanoseconds -> duration<float>:   yes
time_point - time_point:                   yes
time_point + time_point:                   no
time_point + duration:                     yes
steady time_point - system time_point:     no
```

`Clock::restart` relies on the fourth line: `now - last_` is a
`nanoseconds`, implicitly convertible to `duration<float>`. The last line
is the clock in the type at work: the two clocks' epochs are unrelated.

#### steady_clock Versus system_clock

`system_clock` (C++20 [time.clock.system]) is the wall clock: it tells
the date, and the user or a network time daemon can change it.
`steady_clock` (C++20 [time.clock.steady]) is *monotonic*: its time
points never decrease and advance at a steady rate, unrelated to the
calendar. `high_resolution_clock` (C++20 [time.clock.hires]) is the clock
with the shortest tick and may alias either. Frame timing needs
differences, not dates, so it uses `steady_clock`: a stopwatch, which only
counts up, rather than the clock on the wall, which can be set back an
hour.

**Example 9.5** (A wall clock that jumps). `FakeWallClock` imitates
`system_clock` and is set back one hour during the second frame, as a
time daemon might do; `FakeClock` runs alongside.

```text
--- Example 9.5: A wall clock that jumps
steady_clock::is_steady = true, system_clock::is_steady = false
high_resolution_clock is system_clock: true
frame 1: wall dt = 0.016 s, steady dt = 0.016 s
frame 2: wall dt = -3599.984 s, steady dt = 0.016 s
accumulator after the jump: -3599.984 s -> no step runs for 3600 s of real time
```

In the fixed-step loop of [§9.2](09-game-loop.md#92-the-fixed-timestep) a
negative frame time drives the accumulator an hour below zero, freezing
the game for an hour; a jump forward would demand 216 000 catch-up steps.
On libstdc++ `high_resolution_clock` is `system_clock`, so engines name
`steady_clock` explicitly.

#### Exercises

**Exercise 9.3.** What do `duration_cast<milliseconds>`, `round`, `ceil`
and `floor` give for `nanoseconds(16'999'999)`? And `duration_cast` and
`floor` for `nanoseconds(-16'999'999)`?

<details><summary>Answer</summary>

For the positive value: 16, 17, 17 and 16 ms. For the negative value,
`duration_cast` truncates toward zero and gives −16 ms, while `floor`
rounds toward negative infinity and gives −17 ms. The difference matters
for durations that can be negative, such as the jump of Example 9.5.

</details>

**Exercise 9.4.** Which of these compile, and with what values?
`milliseconds m = seconds(2);` `seconds s = milliseconds(2500);`
`duration<double> d = milliseconds(2500);`

<details><summary>Answer</summary>

The first compiles (2000 ms): seconds to milliseconds is exact. The
second does not: 2500 ms is not a whole number of seconds, so it needs
`duration_cast` (which would give 2 s). The third compiles and holds 2.5:
a floating-point destination accepts any duration implicitly.

</details>

### 9.1.3 Variable Time Steps and Their Failures

The variable-step loop works for constant velocity. This section shows
two ways it fails once the simulation does anything more interesting.

#### Frame-Rate-Dependent Physics

The course's physics step ([§11.2.1](11-collision-physics.md#1121-eulers-method-in-two-orders)) is
*semi-implicit Euler*: velocity is updated first, then position moves
with the *new* velocity.

```cpp
static void integrate(Body& body, Vec2 gravity, float dt)
{
    body.velocity += gravity * dt;
    body.position += body.velocity * dt;
}
```

Every integrator's error depends on its step `h`; if `h` is the frame
time, the result depends on the frame rate. For a body falling from rest
the error has a closed form: after `n` steps the
velocity is `v_n = −g h n`, and the position sums those velocities,

    y_n = y₀ − g h² (1 + 2 + … + n) = y₀ − g h² n(n + 1)/2

After one second (`n h = 1`) this is `y₀ − (g/2)(1 + h)`, against the
exact `y₀ − g/2`: an error of `g h/2`, proportional to the step.

**Example 9.6** (Frame-rate-dependent physics). A ball dropped from 10 m
is integrated with `integrate` for one second, one step per frame.

```text
--- Example 9.6: Frame-rate-dependent physics
drop from 10 m for 1 s with integrate(), one step per frame:
   30 fps: y = 4.93150 m   (closed form 10 - g/2 (1 + h) = 4.93150)
   60 fps: y = 5.01325 m   (closed form 10 - g/2 (1 + h) = 5.01325)
  144 fps: y = 5.06095 m   (closed form 10 - g/2 (1 + h) = 5.06094)
  exact:   y = 5.09500 m
```

Same game, same second, three heights: a 30 Hz laptop drops the ball
13 cm further than a 144 Hz monitor (the last digit at 144 fps differs
because `integrate` works in `float`). The same effect decides whether a
jump clears a ledge, and networked machines disagree about positions.

#### Hitches and Tunnelling

A *hitch* is a single long frame: the operating system swaps a page in,
the player drags the window, a debugger stops at a breakpoint. A variable
step then advances the world by the whole hitch at once. Collision tests
in most games are *discrete*: they check positions after each step, not
the path between. A fast object can jump from one side of a thin obstacle
to the other without ever being inside it, which is called *tunnelling*.

**Example 9.7** (A hitch makes a bullet tunnel). A bullet flies at
20 m/s toward a wall occupying 1.1 m ≤ x ≤ 1.5 m. Each frame moves it by
`speed × dt` and tests whether it is inside the wall.

```text
--- Example 9.7: A hitch makes a bullet tunnel
steady 60 Hz:
  frame 1: dt =  16.7 ms  x 0.000 -> 0.333  
  frame 2: dt =  16.7 ms  x 0.333 -> 0.667  
  frame 3: dt =  16.7 ms  x 0.667 -> 1.000  
  frame 4: dt =  16.7 ms  x 1.000 -> 1.333  HIT
two 60 Hz frames, then a 100 ms hitch:
  frame 1: dt =  16.7 ms  x 0.000 -> 0.333  
  frame 2: dt =  16.7 ms  x 0.333 -> 0.667  
  frame 3: dt = 100.0 ms  x 0.667 -> 2.667  passed through
```

At 60 Hz each step moves 0.333 m, less than the wall's 0.4 m, so some
sample lands inside; the hitch moves the bullet 2 m at once. Whether it
hits now depends on how busy the machine was
([§11.4.1](11-collision-physics.md#1141-tunnelling-and-continuous-collision)
treats the cure).

#### Exercises

**Exercise 9.5.** Using the closed form of Example 9.6, what frame rate
brings the one-second fall within 1 cm of the exact height?

<details><summary>Answer</summary>

The error is `g h/2 < 0.01 m`, so `h < 0.01/4.905 = 0.002039 s`, a frame
rate above 490.5 Hz: 491 Hz. First-order methods converge slowly, one
reason engines do not buy accuracy with frame rate.

</details>

**Exercise 9.6.** In Example 9.7, what is the highest speed at which a
point-sized bullet can never pass through the 0.4 m wall at a steady
60 Hz? When is "multiply by `dt`" enough for frame-rate independence?

<details><summary>Answer</summary>

The step must not exceed the thickness: `v/60 ≤ 0.4`, so `v ≤ 24 m/s`.
Multiplying by `dt` is exact only when the quantity changes linearly over
a frame (constant velocity, a countdown timer). It fails for any
numerical integration of something nonlinear in time (Example 9.6) and
whenever the step decides a discrete outcome such as a collision.

</details>

## 9.2 The Fixed Timestep

The fix is to stop advancing the simulation by the frame time. The
simulation advances only in steps of one fixed size `Δ` (1/60 s in the
course), and each frame runs as many steps as the elapsed real time pays
for. This sub chapter builds the loop, shows that it conserves time when
time is an integer, and explains the pattern of step counts.

### 9.2.1 The Accumulator Loop

The loop keeps one extra variable, the *accumulator*: real time that has
elapsed but has not yet been simulated.

#### Fiedler's Pattern

Each frame adds its duration to the accumulator and spends it in whole
steps of `Δ`. From `demo_game_loop`:

```cpp
accumulator += frame_time;
while (accumulator >= dt) {
    prev_pos = pos;
    pos += velocity * dt;          /* simulate ONE fixed step */
    accumulator -= dt;
}
float alpha = accumulator / dt;    /* how far INTO the next step we are */
Vec2 render_pos = lerp(prev_pos, pos, alpha);
```

Think of a coin-operated machine: frame time is coins dropped in, each
step costs one token of `Δ`, and the accumulator is the change in the
tray. A long frame pays for several steps, a short one perhaps for none.
The physics never sees a step of any size but `Δ`. The change as a
fraction of one token, `alpha = accumulator/Δ` in [0, 1), says how
far real time has moved into the next, not yet simulated, step;
[§9.3.2](09-game-loop.md#932-interpolation-the-first-order-hold) explains
how the renderer uses it.

**Example 9.8** (The course's accumulator loop). The loop of
`demo_game_loop` on the course's five synthetic frame times, with a ball
moving 60 units per second, so one step moves it 1 unit.

```text
--- Example 9.8: The course's accumulator loop
frame 1 (16.000 ms): 0 step(s), sim x =  0.000, render x =  0.000 (alpha 0.960)
frame 2 (34.000 ms): 3 step(s), sim x =  3.000, render x =  2.000 (alpha 0.000)
frame 3 ( 8.000 ms): 0 step(s), sim x =  3.000, render x =  2.480 (alpha 0.480)
frame 4 (25.000 ms): 1 step(s), sim x =  4.000, render x =  3.980 (alpha 0.980)
frame 5 (41.000 ms): 3 step(s), sim x =  7.000, render x =  6.440 (alpha 0.440)
```

The 16 ms frame is just short of a 16.67 ms step, so nothing runs and
96 % of a step waits. The second frame brings the total to 50 ms, exactly
three steps (DOCUMENTATION.md says the 34 ms frame runs three steps "to
catch up"; precisely, the 16 ms carried over plus the 34 ms pay for
them). The 8 ms frame only re-renders. In all, 124 ms bought seven steps
with 7.3 ms left over.

#### Frame-Rate Independence

The *sequence* of physics steps no longer depends on frame times; only
*when* each step runs does. Sixty steps are sixty identical calls of
`integrate(b, gravity, 1/60)`, whether they run one per frame, two per
frame or irregularly.

**Example 9.9** (Same steps, any display rate). The fall of Example 9.6
with a fixed 60 Hz step under a 30 Hz display, a 144 Hz display and 400
frames of seeded random length. Time is counted in ticks of 1/720 s, so
`Δ` is 12 ticks. Each run stops after 60 steps and compares the `Body`
byte for byte (`std::memcmp`) with 60 plain steps.

```text
--- Example 9.9: Same steps, any display rate
 30 Hz display:  30 frames for 60 steps, y = 5.01325 m, bit-identical to 60 fps: yes
144 Hz display: 144 frames for 60 steps, y = 5.01325 m, bit-identical to 60 fps: yes
random display:  40 frames for 60 steps, y = 5.01325 m, bit-identical to 60 fps: yes
```

The display rate changes how many frames it takes, never where the ball
ends up. The two loops side by side:

| | variable step | fixed step + accumulator |
|---|---|---|
| step size | the frame time | always `Δ` |
| state after a given game time | depends on frame rate | identical bits |
| a 100 ms hitch | one 100 ms step | six ordinary steps |
| integrator stability | depends on the worst frame | checked once, for `Δ` |
| cost of a slow frame | none | more steps ([§9.4.1](09-game-loop.md#941-the-spiral-of-death)) |
| smooth on screen | follows the frames | needs interpolation ([§9.3](09-game-loop.md#93-rendering-is-sampling)) |

#### Integer Ticks Conserve Time

The loop moves time between three places: elapsed real time, simulated
time and the accumulator. With exact arithmetic it keeps the invariant

    simulated + accumulator = real

after every frame: a frame adds `F` to both sides, and a step moves `Δ`
from the accumulator to simulated time. Nothing is created or lost. With
integer ticks the arithmetic *is* exact, and the program asserts the
invariant with `==`. With `float` seconds every addition rounds.

**Example 9.10** (Integer ticks conserve time; float seconds do not).
100 000 frames of seeded random length, 10 to 30 ms, run once in ticks of
1/6000 s (`Δ` = 100 ticks) and once in `float` seconds with
`Δ = 1.0f/60.0f`.

```text
--- Example 9.10: Integer ticks conserve time; float seconds do not
100000 frames, 1996.560 s of real time
ticks: sim + acc - real = 0 ticks exactly; 119793 steps
float: real clock off by -0.034 s, sim clock off by +3.117 s, sim + acc - real = +3.152 s
```

The tick version balances to the tick and ran exactly `⌊real/Δ⌋` steps.
The `float` version ran the same steps, because its accumulator stays
below `Δ` and so stays precise, but its totals are wrong: simulated time
is off by three seconds after 33 minutes, real time by 34 ms. Real time
adds random amounts whose rounding errors partly cancel; simulated time
adds the same `Δ` every time, so every addition rounds the same way
([§9.4.2](09-game-loop.md#942-float-clocks) measures that bias).

#### Exercises

**Exercise 9.7.** Trace the loop for three frames of 20 ms with
`Δ = 1/60 s`. Give the steps and `alpha` after each frame.

<details><summary>Answer</summary>

In ticks of 1/6000 s, frames are 120 ticks and `Δ` is 100. Frame 1:
accumulator 120, one step, 20 left, `alpha` = 0.2. Frame 2: 140, one
step, 0.4. Frame 3: 160, one step, 0.6. The leftover grows by 20 ticks a
frame until the fifth frame pays for two steps.

</details>

**Exercise 9.8.** Find the bug: `while (accumulator > dt)`. Run it in
your head on a display whose frames last exactly `Δ`.

<details><summary>Answer</summary>

Frame 1 leaves exactly `Δ` in the accumulator and runs nothing; every
later frame brings it to `2Δ`, runs one step and leaves `Δ` again. The
program prints steps `0 1 1 1 1` with `alpha` stuck at 1.0: the
simulation is permanently one step behind, and `alpha` leaves [0, 1).

</details>

### 9.2.2 The Accumulator as a Phase Accumulator

The steps per frame follow a pattern with a name and a formula.

#### Steps per Frame as a Beatty Sequence

Let every frame last `F` and let `r = F/Δ`, the steps one frame pays for
on average. Start with an empty accumulator. After `k` frames real time is
`kF`, and the loop has run every step that fits: `⌊kr⌋` steps in total
(`⌊x⌋` is the floor, the largest integer not above `x`). So frame `k + 1`
runs

    n_k = ⌊(k + 1) r⌋ − ⌊k r⌋

steps: the increments of the *Beatty sequence* `⌊kr⌋`, called a
*mechanical word*. When `r` is irrational it
never repeats and is called *Sturmian*; when `r = p/q` in lowest terms,
as for any two integer rates, it repeats every `q` frames with `p` steps
per period. (THEORY.md calls the sequence Sturmian in both cases;
strictly, that name belongs to irrational `r`.)

**Example 9.11** (Steps per frame as a Beatty sequence). A 60 Hz
simulation on a 50 Hz display has `r = 6/5`; on a 75 Hz display,
`r = 4/5`. The program runs the loop and evaluates the formula
separately.

```text
--- Example 9.11: Steps per frame as a Beatty sequence
50 Hz display, r = 6/5: loop 1 1 1 1 2 1 1 1 1 2 ...  formula 1 1 1 1 2 1 1 1 1 2 ...  match: yes, 60 steps in 50 frames
75 Hz display, r = 4/5: loop 0 1 1 1 1 0 1 1 1 1 ...  formula 0 1 1 1 1 0 1 1 1 1 ...  match: yes, 40 steps in 50 frames
```

Both patterns repeat every five frames, because `q = 5`.

#### The Same Algorithm Elsewhere: DDS and Bresenham

The loop "add `F`; while at least `Δ`, subtract `Δ` and emit" appears in
two other classic places.

A *numerically controlled oscillator*, the heart of a direct digital
synthesiser (DDS), adds a fixed increment to a *phase accumulator* on
every tick of a reference clock and emits one output cycle each time the
register wraps. The output frequency is the increment's fraction of the
register's range times the reference rate: the same `r`. In the game
loop the display is the reference clock, the frame time the increment,
`Δ` the range, each wrap a physics step, and `alpha` the phase.

Bresenham's (1965) line algorithm draws a line of slope `p/q` on a pixel
grid with an error term: add the slope each column, and when the error
passes a whole pixel, step up a row and subtract one. Its row increments
are the loop's step counts. The classic algorithm starts the error at
half a pixel so that it *rounds* to the nearest row; in the game loop
that is an accumulator started at `Δ/2`.

**Example 9.12** (The same sequence from Bresenham and a phase
accumulator). The row increments of the line from (0, 0) to (50, 60),
floored and rounded, against the loop started at 0 and at `Δ/2`.

```text
--- Example 9.12: The same sequence from Bresenham and a phase accumulator
line y = floor(1.2 x), increments: 1 1 1 1 2 1 1 1 1 2
accumulator starting at 0:         1 1 1 1 2 1 1 1 1 2
line y = round(1.2 x), increments: 1 1 2 1 1 1 1 2 1 1
accumulator starting at dt/2:      1 1 2 1 1 1 1 2 1 1
```

The initial accumulator is a *phase offset*: it moves the double step
within the pattern but does not change how often it occurs.

#### Balance and Average Rate

Two properties follow from the formula. The sum over the first `N`
frames telescopes to `⌊N r⌋`, so the average is `r` with an error below
`1/N`, and exactly `r` over whole periods. And the sequence is
*balanced*: any two windows of the same length `w` contain `⌊w r⌋` or
`⌈w r⌉` steps, never further apart than one. The steps are spread as
evenly as whole numbers allow. No integer schedule could judder less, and
yet, as [§9.3](09-game-loop.md#93-rendering-is-sampling) shows, it still
judders.

**Example 9.13** (Balance, average rate and a 59.94 Hz display). Many
televisions run at 60000/1001 ≈ 59.94 Hz, a legacy of colour broadcast.
A 60 Hz simulation on one has `r = 1001/1000`; with ticks of 1/60000 s,
`Δ` is 1000 ticks and a frame 1001.

```text
--- Example 9.13: Balance, average rate and a 59.94 Hz display
3000 frames: 3003 steps; double-step frames: 1000 2000 3000  (every 16.6833 s)
window sums differ by at most 1 (w = 1..60): 50 Hz yes, 59.94 Hz yes
```

The count is `⌊3000 × 1.001⌋ = 3003`: a game perfectly smooth at 60 Hz
shows a hitch every 16.7 seconds on such a television, unless it
interpolates.

#### Exercises

**Exercise 9.9.** With `Δ = 1/60 s` and a 144 Hz display, compute `r`
and the step pattern.

<details><summary>Answer</summary>

`r = 60/144 = 5/12`, so the pattern has period 12 frames with 5 steps:
`⌊5(k+1)/12⌋ − ⌊5k/12⌋` gives `0 0 1 0 1 0 0 1 0 1 0 1`. The program
confirms it with ticks of 1/720 s (`Δ` = 12, frame = 5).

</details>

**Exercise 9.10.** In Example 9.13, how often in seconds does the double
step occur, and what happens on a 60.06 Hz display?

<details><summary>Answer</summary>

Every 1000 frames of 1001/60000 s: 16.683 s. At 60.06 Hz a frame is a
little shorter than `Δ`, `r` is a little below 1, and about once every
1000 frames a frame runs *zero* steps: the picture freezes for a frame
instead of jumping.

</details>

### 9.2.3 Choosing the Step

With the step fixed, its size is a design decision made once. This
section lists what it controls and looks at the integrator inside it.

#### Step Size Trade-offs

A smaller `Δ` costs more steps per second and raises three limits. The
integrator stays stable for stiffer springs: semi-implicit Euler needs
`ωΔ < 2`, where `ω` is the angular frequency of the fastest oscillation
in the system (derived below). Fast objects tunnel less: a body of size
`s` cannot skip an obstacle of its own thickness while it moves less than
`s` per step. And the interpolation latency of
[§9.3.3](09-game-loop.md#933-extrapolation-and-latency) shrinks.

**Example 9.14** (Choosing the step).

```text
--- Example 9.14: Choosing the step
rate    dt (ms)   omega_max = 2/dt   f_max      tunnel speed (0.5 m body)
 30 Hz   33.333      60.0 rad/s        9.5 Hz    15.0 m/s
 60 Hz   16.667     120.0 rad/s       19.1 Hz    30.0 m/s
120 Hz    8.333     240.0 rad/s       38.2 Hz    60.0 m/s
240 Hz    4.167     480.0 rad/s       76.4 Hz   120.0 m/s
```

At 60 Hz the stiffest spring has `ω = 120 rad/s`, a 19.1 Hz oscillation.
The sampling theorem would allow up to the Nyquist limit `ω < π/Δ`: the
integrator fails first. Stiff contacts at game rates therefore need
substepping, implicit integration or position-based solvers rather than
stiffer springs ([§11.4.2](11-collision-physics.md#1142-stiff-contacts)).

#### Semi-Implicit Euler inside the Step

Take the physicist's first test problem, the harmonic oscillator
`ẍ = −ω²x`, with step `h`. *Explicit Euler* updates both variables from
the old state; semi-implicit Euler, the course's `integrate`, updates
velocity first and moves position with the new velocity:

    explicit:       x' = x + h v,           v' = v − h ω² x
    semi-implicit:  v' = v − h ω² x,        x' = x + h v'

As a matrix acting on `(x, v)`, semi-implicit Euler is

    A = [[1 − h²ω², h], [−hω², 1]],    det A = 1,    trace A = 2 − h²ω²

A determinant of 1 means the map preserves area in the `(x, v)` plane,
the defining property of a *symplectic* method in one degree of freedom.
The eigenvalues satisfy `λ² − (2 − h²ω²)λ + 1 = 0`. For `hω < 2` the trace
lies between −2 and 2, the roots are complex conjugates with product 1,
and both lie on the unit circle: nothing grows. For `hω > 2` the roots
are real with product 1, one exceeds 1 in magnitude, and the solution
grows geometrically. Explicit Euler's matrix has determinant `1 + h²ω²`
and eigenvalues of modulus `√(1 + h²ω²) > 1` for every step.
[§11.2.3](11-collision-physics.md#1123-energy-symplecticity-and-order)
develops this, including the shadow energy semi-implicit Euler conserves.

**Example 9.15** (Semi-implicit Euler inside the step). An oscillator
with `ω = 1`, `x = 1`, `v = 0`, 1000 steps of `h = 0.1` by both methods,
and the *spectral radius* (largest eigenvalue modulus) of the
semi-implicit matrix on either side of `hω = 2`.

```text
--- Example 9.15: Semi-implicit Euler inside the step
omega = 1, h = 0.1, 1000 steps: relative energy error
  explicit Euler:      2.10e+04   (closed form (1 + h^2)^1000 - 1 = 2.10e+04)
  semi-implicit Euler: max 5.26e-02   (bound h/(2 - h) = 5.26e-02)
spectral radius, semi-implicit: h*omega = 1.9: 1.000000   h*omega = 2.1: 1.877328
spectral radius, explicit: h*omega = 0.01: 1.000050
```

Explicit Euler's energy grows by `1 + h²` per step, to 21 000 times its
start; semi-implicit Euler's stays inside a 5.26 % band. Beyond `hω = 2`
it too grows, by 1.877 per step (confirmed by power iteration). Even at
`hω = 0.01` explicit Euler grows by 1.00005 per step: slowly, but forever.

#### Exercises

**Exercise 9.11.** At a 120 Hz step, what is the stiffest oscillation
semi-implicit Euler can simulate stably, in rad/s and in Hz?

<details><summary>Answer</summary>

`ω < 2/Δ = 240 rad/s`, which is `240/2π = 38.2 Hz`. Doubling the rate
doubles the limit, at twice the cost.

</details>

**Exercise 9.12.** A refactoring swaps the two lines of `integrate`, so
position moves with the *old* velocity. Which method is this, and what
happens to the energy in Example 9.15 after 1000 steps?

<details><summary>Answer</summary>

Explicit Euler. The energy is multiplied by `1 + h² = 1.01` per step, so
by `1.01^1000 ≈ 20 959`. Springs gain energy and stacks of bodies
explode; a test like Example 9.15 catches the swap at once.

</details>

## 9.3 Rendering Is Sampling

The fixed step solves the simulation's problem and creates one for the
picture. The simulation produces states at the step rate `1/Δ`; the
display draws at its own rate `1/F`. Drawing is sampling a sampled
signal again, and sampling theory says what that does.

### 9.3.1 Judder: The Zero-Order Hold

The simplest renderer draws the latest simulated state. This section
measures what the player sees.

#### Two Clocks, Two Rates

Showing the latest sample and holding it until the next arrives is a
*zero-order hold*: the displayed position is a staircase of simulated
positions. When the display and step rates differ, the number of steps between pictures follows the
Beatty sequence of [§9.2.2](09-game-loop.md#922-the-accumulator-as-a-phase-accumulator),
so an object at constant velocity appears to move unevenly. That stutter
is *judder*. Film shows the same thing: 24 frame/s film on a 60 Hz
television holds frames alternately for three and two refreshes
("3:2 pulldown"), and slow pans visibly stutter.

**Example 9.16** (A 60 Hz simulation on a 50 Hz display). One second,
50 frames of 120 ticks, `Δ` = 100 ticks; the object moves 1 unit per
step.

```text
--- Example 9.16: A 60 Hz simulation on a 50 Hz display
steps per frame: 1 1 1 1 2 1 1 1 1 2 ...  (60 steps in 1 s)
shown displacement per frame (units): 1 1 1 1 2 1 1 1 1 2 ...
stddev of displacement: 0.4000 over all 50 frames, 0.4061 over frames 3..50
```

The object should move 1.2 units per frame; it is shown moving 1, 1, 1,
1, then 2, a jump ten times a second. Over whole periods the standard
deviation of the displacement is exactly 0.4 (four values 0.2 below the
mean, one 0.8 above). THEORY.md quotes 0.4061 because it measures frames
3 to 50, 48 values that are not a whole number of periods.

#### The Judder Spectrum

Judder is periodic, so it has a spectrum. The *discrete Fourier
transform* (DFT) of the step counts over one second,
`S(k) = Σ_j n_j e^{−2πi kj/50}`, has bin `k` at `k` Hz. To predict the
lines, write the floor as `⌊x⌋ = x − {x}`, with `{x}` the fractional
part:

    n_k = r + {k r} − {(k + 1) r}

The fractional part is a sawtooth of period 1, whose Fourier series
contains every harmonic `sin(2πmx)`. At `x = kr`, harmonic `m` oscillates
at `m r` cycles per frame, that is, `m × 60 Hz` sampled at 50 Hz.
Sampling *aliases* a frequency onto its distance from the nearest
multiple of the sampling rate, so the judder lines are the aliases of the
harmonics of the step rate:

    60 → 10 Hz,  120 → 20 Hz,  180 → 20 Hz,  240 → 10 Hz,  300 → 0 Hz

THEORY.md calls the 10 Hz line the *beat frequency* `|60 − 50|`, the rate
at which two close tones throb together. For these rates beat and alias
coincide; in general the alias is the rule (Exercise 9.13).

**Example 9.17** (The judder spectrum).

```text
--- Example 9.17: The judder spectrum
DFT of steps per frame over 1 s (bin k = k Hz):  10 Hz |S| = 10.000  20 Hz |S| = 10.000
harmonics of 60 Hz seen at 50 Hz:  60 -> 10  120 -> 20  180 -> 20  240 -> 10  300 -> 0
```

Exactly two lines, of equal height: each period is the constant 1 (only
in the zero bin) plus one extra step, worth modulus 1 in every bin of a
five-point DFT, times ten periods.

#### Exercises

**Exercise 9.13.** With `Δ = 1/60` and a 144 Hz display, where are the
judder lines? Is "beat frequency `|60 − 144|`" the right description?

<details><summary>Answer</summary>

The pattern of Exercise 9.9 repeats every 12 frames, 12 times a second,
so lines can only be at multiples of 12 Hz up to the Nyquist limit of
72 Hz. The harmonics of 60 Hz alias at 144 Hz to 60, 24 (from 120), 36
(180), 48 (240), 12 (300) and 72 (360), and the program's DFT finds lines
at exactly 12, 24, 36, 48, 60 and 72 Hz. `|60 − 144| = 84 Hz` is above
Nyquist and is no line at all; the lowest line is the pattern's
repetition rate, 12 Hz.

</details>

**Exercise 9.14.** A 60 Hz simulation runs on a 60 Hz display whose
frames jitter: 99, 101, 99, 101, … ticks with `Δ` = 100. What does the
loop do from an empty accumulator, and from one started at `Δ/2`?

<details><summary>Answer</summary>

From 0 the first frame runs no step and the second runs two: `0 2 0 2 …`,
maximal judder although the rates match, because the accumulator sits at
the step boundary where tiny jitter flips the decision. From `Δ/2` it
stays mid-range and every frame runs exactly one step. The initial phase
of Example 9.12 is a real design choice.

</details>

### 9.3.2 Interpolation: The First-Order Hold

The cure for judder costs one step of delay. This section shows the
cure, proves where the delay comes from, and lists what must not be
blended.

#### Blending Two States with alpha

The renderer keeps the last two states, `prev` and `cur`, and draws
`lerp(prev, cur, α)` with the `lerp` of [§3.2.2](03-game-math.md#322-interpolation-clamping-and-angles), where `α` is the
accumulator's fraction of a step. Joining samples with straight lines
instead of holding each one is a *first-order hold*. For constant
velocity the straight line between two samples *is* the true path, so
the first-order hold reconstructs the motion exactly.

**Example 9.18** (Interpolation removes judder). Example 9.16 with
interpolated positions.

```text
--- Example 9.18: Interpolation removes judder
interpolated displacement per frame: 1.200 1.200 1.200 1.200 1.200 1.200 1.200 1.200 ...
stddev: 0.4061 (no interpolation) vs 2.52e-15 (interpolated)
```

Every frame moves the object the true 1.2 units; the remaining
2.5 × 10⁻¹⁵ is `double` rounding. The course's demo shows the same on its
five frames: in frame 3 of Example 9.8 no step runs, yet `render x`
advances from 2.000 to 2.480 because `α` went from 0 to 0.48.

#### Displayed Time Is real − Δ

What time does the interpolated picture show? Let `T_sim` be the time of
`cur`, so `prev` is the state at `T_sim − Δ`. Blending with weight `α`
gives the state at

    T_sim − Δ + αΔ = T_sim − Δ + accumulator = T_real − Δ

by the conservation law of [§9.2.1](09-game-loop.md#921-the-accumulator-loop).
The picture always shows the world exactly one step in the past, whatever
the frame times. Interpolation is a live broadcast with a short fixed
delay: the delay is what allows the smoothing, and because it is fixed,
the viewer never sees it vary.

**Example 9.19** (The interpolated state is the state at real − dt).
20 000 frames of seeded random length, 1 to 300 ticks, with an object at
constant speed. On each frame the drawn position is compared with the
true position at `real − Δ`.

```text
--- Example 9.19: The interpolated state is the state at real - dt
20000 frames of 1..300 ticks: |shown - x(real - dt)| < 1e-9 on every frame: yes
```

Short frames and long ones alike: the identity holds on all of them,
to rounding. (A frame ending before the first step would be skipped:
there is no earlier state to show.)

#### What Not to Interpolate

`lerp` blends numbers, and not every state lives on a number line.

*Angles wrap around.* A heading going from 350° to 10° turned 20°
through north; blending the numbers goes the long way, through 180°. The
fix is to blend along the shortest arc: reduce the difference to
[−180°, 180°] with `std::remainder(b − a, 360)` (both ends occur only for
an exactly opposite heading), blend, and wrap. (3D
rotations use quaternion `slerp` for the same reason; see
[§3.4.3](03-game-math.md#343-interpolating-rotations).)

*Discontinuities are not motion.* When an object teleports or respawns,
`prev` and `cur` are unrelated, and the blend draws it somewhere on the
line between for a frame. The fix is to set `prev = cur` whenever a state
changes discontinuously.

**Example 9.20** (What not to interpolate).

```text
--- Example 9.20: What not to interpolate
heading 350 -> 10 deg, alpha 0.5: naive lerp 180.0 deg, shortest arc 0.0 deg
teleport 0 -> 100, alpha 0.25: lerp shows 25.0; with prev reset to cur: 100.0
```

Both bugs last a single frame, which makes them hard to catch by eye.

#### Exercises

**Exercise 9.15.** In Example 9.8, predict `render x` for frame 4 from
the printed `sim x` values and `alpha`, and check it with the identity
of this section.

<details><summary>Answer</summary>

Frame 4 ran one step from 3 to 4, so `render x = 3 + (4 − 3) × 0.98 =
3.98`. By the identity: real time is 83 ms, minus 16.67 ms is 66.33 ms,
and at 60 units per second that is 3.98.

</details>

**Exercise 9.16.** A programmer sets `prev_pos = pos` once per frame,
before the `while` loop, instead of inside it. What does the player see
on a frame that runs three steps?

<details><summary>Answer</summary>

`prev` is then the state before all three steps, so the blend spans `3Δ`
while `α` is a fraction of one step: the drawn position lags far behind,
then jumps when the next frame resets `prev`. The identity above needs
`prev` to be exactly one step older than `cur`.

</details>

### 9.3.3 Extrapolation and Latency

Interpolation's delay can be removed by predicting instead of blending.
This section weighs that trade.

#### One Step of Latency

*Latency* is the delay between an event and its appearance on screen.
Interpolation adds a fixed `Δ` to whatever latency input handling and the
display already have, so an object moving at speed `v` is drawn `vΔ`
behind its simulated position.

**Example 9.21** (One step of latency). The delay and position lag of a
6 m/s ball at three step rates, and the lag measured on every frame of
the 50 Hz run of Example 9.16.

```text
--- Example 9.21: One step of latency
 30 Hz simulation: interpolation delay 33.333 ms; a 6 m/s ball is drawn 0.200 m behind
 60 Hz simulation: interpolation delay 16.667 ms; a 6 m/s ball is drawn 0.100 m behind
120 Hz simulation: interpolation delay  8.333 ms; a 6 m/s ball is drawn 0.050 m behind
measured on the 50 Hz run: lag = 100 ticks (16.667 ms) on every frame: yes
```

Because the delay is constant, most players never notice it.

#### Extrapolation Overshoots

*Extrapolation* draws `cur + v·αΔ`, the state *predicted* for the
current real time. It has no delay and is exact for constant velocity.
When velocity changes inside the predicted interval (a bounce, a stop, a
turn), the object is drawn where it never was. Interpolation shows only
positions between two real states; extrapolation shows positions beyond
the last one: a weather forecast against a weather report.

**Example 9.22** (Extrapolation overshoots a wall). A ball moves at
6 m/s toward a wall at `x = 1.05 m` and bounces; the simulation runs at
60 Hz and the display at 50 Hz.

```text
--- Example 9.22: Extrapolation overshoots a wall
max drawn x: extrapolated 1.080 m, interpolated 1.000 m (wall at 1.05 m)
extrapolation first draws the ball inside the wall on frame 9; deepest 0.030 m
```

The extrapolated ball is drawn 3 cm inside the wall; the interpolated one
never passes 1.000 m. The overshoot is bounded by one step's travel,
`vΔ = 0.1 m`.

#### Exercises

**Exercise 9.17.** A game simulates at 30 Hz to save CPU time and
interpolates. How much latency does interpolation add, and how far
behind is a 6 m/s ball drawn?

<details><summary>Answer</summary>

One step: 33.3 ms, and `6 × (1/30) = 0.2 m`. Halving the step rate
doubles both.

</details>

**Exercise 9.18.** Show that for a ball bouncing off a wall, the
extrapolated position overshoots the wall by less than `|v|Δ`, and say
when the bound is approached.

<details><summary>Answer</summary>

The extrapolation is `cur + v·αΔ` with `0 ≤ α < 1` and `cur` on the legal
side of the wall, so it lies less than `|v|Δ` beyond `cur`, hence beyond
the wall. The bound is approached when `cur` is right at the wall and
`α` is close to 1.

</details>

## 9.4 When the Loop Goes Wrong

The fixed-step loop can fall behind faster than it catches up, and it
can lose time stored in the wrong type. This sub chapter analyses both
and ends with testing the loop.

### 9.4.1 The Spiral of Death

A loop that needs more real time to simulate a step than the step covers
is doomed without help. This section quantifies that.

#### An Unstable Recurrence

Let each step cost `c` seconds of real time and everything else in a
frame cost `R`. A frame that runs `n` steps lasts about `R + c·n`, and the
next frame must pay for that much time, so it runs about

    n' = (R + c·n)/Δ = R/Δ + (c/Δ)·n

steps: a linear recurrence with slope `c/Δ`. If `c < Δ` the slope is
below 1 and `n` settles to the fixed point `n* = (R/Δ)/(1 − c/Δ)`. If
`c > Δ` the slope exceeds 1 and every deviation is multiplied: more
steps make the frame longer, which demands more steps. This is the
*spiral of death*: debt that grows faster than it is repaid. With
`c = 1.2Δ` it compounds at 20 % per frame.

**Example 9.23** (The spiral of death). `R = Δ`, `c = 1.2 Δ`, integer
ticks with `Δ` = 100.

```text
--- Example 9.23: The spiral of death
step cost 1.2 dt, steps per frame: 2 3 5 7 9 12 15 19 24 30 37 45
ratio of the last two: 1.216; the map n -> 1 + 1.2 n has slope 1.2
```

The step count grows geometrically with ratio tending to 1.2; within a
couple of seconds each frame takes seconds and the game looks frozen.

**Example 9.24** (A stable loop: step cost 0.5 dt). The same with
`c = 0.5 Δ`, where `n* = 1/(1 − 0.5) = 2`.

```text
--- Example 9.24: A stable loop: step cost 0.5 dt
step cost 0.5 dt, steps per frame: 1 2 2 2 2 2 2 2 2 2 2 2
fixed point n* = (R/dt) / (1 - c/dt) = 2.0
```

Two steps per frame, each frame lasting `Δ + 2 × 0.5Δ = 2Δ`: the loop pays
exactly for itself.

#### Clamping as Anti-Windup

When `c > Δ` no loop can keep up; the only choice is how to fall behind.
The standard answer is to *clamp* the frame time before it enters the
accumulator, `frame = min(frame, max_frame)`, and drop the rest. In
control-engineering terms the loop is a feedback system, the clamp is a
*saturation* that bounds the recurrence, and it acts as *anti-windup*:
the guard that stops a controller's integrator from accumulating an error
it can never work off. The accumulator is exactly such an integrator.

**Example 9.25** (Clamping the frame time). Example 9.23 with the frame
time clamped to `2.5Δ`, measured over 1200 frames.

```text
--- Example 9.25: Clamping the frame time
frame time clamped to 2.5 dt, steps per frame: 2 2 3 2 3 2 3 2 3 2 3 2
game time / real time = 0.625 (slow motion, not a freeze)
```

The steps stay at 2 or 3, averaging 2.5. Each frame lasts about
`Δ + 2.5 × 1.2Δ = 4Δ` and advances the game `2.5Δ`: 0.625 of real speed,
slow motion instead of a freeze, and normal speed once the load is gone.

#### Exercises

**Exercise 9.19.** With `R = Δ` and `c = 0.8Δ`, find the fixed point and
describe how the loop reaches it.

<details><summary>Answer</summary>

`n* = 1/(1 − 0.8) = 5`. The slope 0.8 is below 1, so the count climbs to
5 and stays: the program prints `1 2 3 3 4 4 4 4 4 5 5 5 …`, with mean
exactly 5.00 over the last 20 frames. The approach is slow because each
frame removes only 20 % of the remaining distance.

</details>

**Exercise 9.20.** Why clamp the frame time *before* it enters the
accumulator, rather than only limiting how many steps the `while` loop
may run?

<details><summary>Answer</summary>

A step limit alone leaves the unspent time in the accumulator, which
keeps growing during the overload (windup). When the load ends, the loop
works off the backlog at the step limit, fast-forwarding the game for as
long as the overload lasted. Clamping the input, or discarding the
accumulator's remainder along with the step limit, throws the
unaffordable time away at once.

</details>

### 9.4.2 Float Clocks

The second failure is slower and quieter: absolute time kept as a
`float` number of seconds, the most common timing mistake in game code.

#### Spacing Grows with Magnitude

A `float` has a 24-bit *significand* (its binary digits) and an
exponent. Within a *binade*, `2^e ≤ t < 2^{e+1}`, representable values are
evenly spaced by `2^{e−23}`, one *ulp* (unit in the last place), and the
spacing doubles with each binade. A float clock is a ruler whose marks
get further apart along its length: fine near zero, coarse after an hour.

**Example 9.26** (Float spacing grows with magnitude). The spacing,
measured with `std::nextafter`, at several clock values.

```text
--- Example 9.26: Float spacing grows with magnitude
float: 24 significand bits, epsilon 1.192e-07
  spacing at t =       1 s: 1.192e-07 s
  spacing at t =      60 s: 3.815e-06 s
  spacing at t =    3600 s: 2.441e-04 s
  spacing at t =   16384 s: 1.953e-03 s
  spacing at t =   86400 s: 7.812e-03 s
1/60 s at t = 3600 s is 68.2667 spacings
```

At one hour the spacing is `2⁻¹²` s, about 0.24 ms, and a 1/60 s step is
68.27 spacings, so every addition must round.
`std::numeric_limits<float>::epsilon()` is the spacing at 1.0, `2⁻²³`.

#### One Hour of t += 1/60

Each addition errs by at most half a spacing, and for random increments
the errors partly cancel. A clock adds the *same* increment every frame,
so within a binade every addition rounds the same way, and the errors add
up.

**Example 9.27** (One hour of t += 1/60). The program adds `1.0f/60.0f`
to a `float` 216 000 times and `1.0/60.0` to a `double`. As a second
method it predicts the `float` result binade by binade: with spacing
`u`, every addition moves `t` by `round(a/u)` spacings, where `a` is the
`float` value of 1/60.

```text
--- Example 9.27: One hour of t += 1/60
float t = 3597.207 s (error -2.793 s), double error 1.82e-08 s, ticks: 21600000 / 6000 = 3600.000 s
per-add rounding in the last binades:
  [ 256,  512): spacing 3.052e-05 s, each add moves 546 spacings = 0.016663 s (-4.07e-06)
  [ 512, 1024): spacing 6.104e-05 s, each add moves 273 spacings = 0.016663 s (-4.07e-06)
  [1024, 2048): spacing 1.221e-04 s, each add moves 137 spacings = 0.016724 s (+5.70e-05)
  [2048, 4096): spacing 2.441e-04 s, each add moves  68 spacings = 0.016602 s (-6.51e-05)
binade-by-binade model: t = 3597.207 s
```

After one hour the `float` clock is 2.793 s behind. In the last binade
every frame is 65 µs short, for about 93 000 frames; in the one before,
57 µs long. The bias changes sign between binades but never averages out
within one. The `double` clock is off by 18 ns; the tick clock is exact.

#### Integer Clock, Float Deltas

Hence the rule: keep absolute time as integer ticks (second best, a
`double`), and convert only *differences* to `float`. A difference of two
nearby times is small, and `float` represents small numbers precisely.
This is what `Clock::restart` does: `steady_clock::now()` is 64-bit
nanoseconds, and only `now - last_` becomes `duration<float>`.

**Example 9.28** (Integer clock, float deltas). `FakeClock` is set to one
year, then advanced by one 60 Hz frame.

```text
--- Example 9.28: Integer clock, float deltas
after 1 year: delta from the int64 ns clock = 16.666668 ms
float seconds at 1 year: spacing 2.000 s
int64 nanoseconds overflow after 292.3 years; steady_clock::duration is nanoseconds: yes
```

After a year the integer clock still delivers the delta to `float`
precision (16 666 667 ns, rounded to the nearest `float`), while a
`float` seconds clock cannot tell apart two instants 1 s apart. A signed
64-bit nanosecond count lasts 292 years.

#### Exercises

**Exercise 9.21.** The course's `demo_game_loop` keeps its `accumulator`
in `float` seconds. When does a `float` accumulator become unable to
represent a 1 ms frame? When does a `float` clock `t` lose 1 ms
resolution?

<details><summary>Answer</summary>

The accumulator never does: it stays below `Δ` (Example 9.10), where the
spacing is tiny. The drift problem is in absolute clocks. A `float` `t`
has spacing above 1 ms from `t = 2¹⁴ s = 16 384 s ≈ 4.55 h`, where it
becomes `2⁻⁹ s = 1.95 ms`; just below, it is `2⁻¹⁰ s = 0.977 ms`.

</details>

**Exercise 9.22.** At what value does `t += 1.0f/60.0f` stop changing a
`float` `t`? What does the clock do one binade earlier?

<details><summary>Answer</summary>

The addition rounds back to `t` once `1/60` is less than half the
spacing, that is, once the spacing exceeds 1/30 s. The spacing is
`2⁻⁴ = 0.0625 s` from `t = 2¹⁹ = 524 288 s ≈ 6.07 days`, and there the
clock freezes. One binade earlier the spacing is `2⁻⁵ = 0.03125 s`, and
`1/60` rounds *up* to a whole spacing: the clock runs
0.03125 × 60 = 1.875 times too fast. The program confirms both.

</details>

### 9.4.3 A Testable, Deterministic Loop

This section turns the chapter's injected time into a reusable class
and shows the payoff for replays.

#### Injecting the Clock

A loop that takes its clock as a template parameter runs on `FakeClock`
in tests and `steady_clock` in the game, at no run-time cost: each
instantiation calls its clock's static `now()` directly. This is the
template-parameter technique of
[§4.3.3](04-templates-stl.md#433-lambdas-and-function-objects), often called a
*policy*; a virtual `IClock::now()` would allow
switching clocks at run time, which a game never needs, at the price of
an indirect call.

```cpp
template <class Clock>
class FixedLoop {
public:
    using duration = typename Clock::duration;
    template <class Sim>
    int frame(Sim& sim)
    {
        const auto now = Clock::now();
        duration ft = now - last_;
        last_ = now;
        if (ft > max_frame_) { dropped_ += ft - max_frame_; ft = max_frame_; }
        acc_ += ft;
        int n = 0;
        while (acc_ >= step_) { sim.step(step_); acc_ -= step_; sim_time_ += step_; ++n; }
        return n;
    }
    // constructor, alpha(), sim_time(), accumulator(), dropped() ...
};
```

All bookkeeping is in `Clock::duration`, an integer type, so the
conservation law, now with a term for the clamp, can be checked with `==`
on every frame: `sim_time + accumulator + dropped == real`. Checking a law
that must hold for every input, rather than a few hand-picked cases, is
*property-based testing*.

**Example 9.29** (A loop that takes its clock as a template parameter).
`FixedLoop<FakeClock>` with `Δ` = 16 666 667 ns and a 250 ms clamp runs
10 000 frames of seeded random length (5 to 35 ms), with an 800 ms hitch
whenever the random number is a multiple of 500.

```text
--- Example 9.29: A loop that takes its clock as a template parameter
10000 frames, 15 hitches of 800 ms: invariants held on every frame: yes
most steps in one frame: 15 (bound: max_frame / step = 14, +1 for the carry)
dropped 8.250 s; steps run 12162 = sim time / step
```

All three properties held on every frame. The clamp admits 250 ms,
14.99999 steps, but up to a step may already wait in the accumulator, so
a frame can run 15. Each hitch dropped 550 ms, 8.25 s in all.

#### Bit-Identical Replays

A *replay* records the player's inputs and plays them back; *lockstep*
multiplayer sends only inputs. Both need bit-identical states from the
same inputs, checked by *hashing* the state every frame (here with
FNV-1a, a simple byte-wise hash). A fixed step makes the simulation a
pure function of inputs and step count; frame times drop out of it.

**Example 9.30** (Bit-identical replays need a fixed step). A ball thrown
sideways is simulated for one second on a 60 Hz and a 40 Hz display,
with the fixed step and with a variable step, and the final `Body` is
hashed.

```text
--- Example 9.30: Bit-identical replays need a fixed step
fixed step,    60 Hz display: hash 46fb52be096942f2  y = 5.013251
fixed step,    40 Hz display: hash 46fb52be096942f2  y = 5.013251
variable step, 60 Hz display: hash 46fb52be096942f2  y = 5.013251
variable step, 40 Hz display: hash 956744be68a48006  y = 4.972374
```

With the fixed step both displays agree to the last bit; the variable
step on the 40 Hz display diverges, so a replay recorded on one machine
would not play back on the other.
[§15.4.1](15-mini-game.md#1541-recording-and-playing-back) builds its
replays on this property.

#### Exercises

**Exercise 9.23.** Write a property test for `FixedLoop` that checks
that no frame runs more than `max_frame/step + 1` steps, including frames
after a long pause.

<details><summary>Answer</summary>

Drive `FixedLoop<FakeClock>` from a seeded `std::mt19937`, map engine
output directly to frame lengths (`rng() % range`, as Example 9.29 does,
since the standard distributions may give different values on different
libraries), mix in rare hitches far above the clamp, and assert the bound
after each `frame()`. Also try a `max_frame` that is an exact multiple of
`step` to see whether the `+1` is reached.

</details>

**Exercise 9.24.** Example 9.30 compares `float` states bit for bit. Why
is that right here, when comparing floating-point results with `==` is
usually discouraged?

<details><summary>Answer</summary>

The question is not whether two computations approximate the same real
number but whether they performed the same operations on the same inputs.
IEEE 754 makes each operation deterministic, so identical sequences give
identical bits, and any difference, however small, signals a divergence
that will grow. A tolerance would hide exactly the bugs a replay test
exists to catch.

</details>

## Further reading

- G. Fiedler, *Fix Your Timestep!*, Gaffer On Games (online article), 2004.
- R. Nystrom, *Game Programming Patterns*, Genever Benning, 2014.
- J. Gregory, *Game Engine Architecture*, 3rd ed., CRC Press, 2018.
- ISO/IEC 14882:2020, *Programming languages — C++*, International
  Organization for Standardization, 2020.
- B. Stroustrup, *The C++ Programming Language*, 4th ed., Addison-Wesley,
  2013.
- D. Goldberg, *What Every Computer Scientist Should Know About
  Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- J. E. Bresenham, *Algorithm for Computer Control of a Digital Plotter*,
  IBM Systems Journal, 1965.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*,
  3rd ed., Prentice Hall, 2010.
