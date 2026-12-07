# Embedded Rust Course — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains *what* every function in
`src/main.rs` does and how it maps onto real firmware. This companion
explains *why* it works, for a reader who already writes software for a
living and thinks in linear systems, spectra and conservation laws. Each
chapter below matches the chapter of the same number in DOCUMENTATION.md
and has four parts:

- **Theory**: derivations, invariants, correctness and complexity
  arguments, numerical analysis, and how production systems do it.
- **Worked example**: an excerpt of `src/bin/theory_examples.rs` with the
  *actual* output of `make theory`. Every number quoted in this file comes
  from that run; every example asserts its own results, and the program exits
  nonzero if any of its 152 checks fails.
- **Exercises**: with answers or hints folded away.
- **Test sketch**: how the chapter's key functions would be pinned down in
  CI.

Several traits recur, each with several implementors, because the same
interface is genuinely reused: `Filter` (EMA, f64 biquad, fixed-point
biquad), `Sensor`, `OutputPin`, `Debounce`, `Checksum`, `SpiMode`, `I2cBus`
and `Controller`.

```bash
make theory   # cargo build --release --offline --bin theory_examples && run it
```

## Table of Contents

1. [Chapter 1 — Integers are the ring Z/2ⁿ](#chapter-1--integers-are-the-ring-z2ⁿ)
2. [Chapter 2 — Ownership as a resource logic](#chapter-2--ownership-as-a-resource-logic)
3. [Chapter 3 — Algebraic data types and niches](#chapter-3--algebraic-data-types-and-niches)
4. [Chapter 4 — Traits, vtables and fat pointers](#chapter-4--traits-vtables-and-fat-pointers)
5. [Chapter 5 — Volatile semantics and MMIO](#chapter-5--volatile-semantics-and-mmio)
6. [Chapter 6 — Zero-sized types and type-state](#chapter-6--zero-sized-types-and-type-state)
7. [Chapter 7 — Monomorphization vs `dyn`](#chapter-7--monomorphization-vs-dyn)
8. [Chapter 8 — A lock-free SPSC queue](#chapter-8--a-lock-free-spsc-queue)
9. [Chapter 9 — Interrupt latency and critical sections](#chapter-9--interrupt-latency-and-critical-sections)
10. [Chapter 10 — Debouncing as filtering plus hysteresis](#chapter-10--debouncing-as-filtering-plus-hysteresis)
11. [Chapter 11 — UART timing, CRCs over GF(2), SPI modes](#chapter-11--uart-timing-crcs-over-gf2-spi-modes)
12. [Chapter 12 — Fixed point: quantization, biquads, CORDIC](#chapter-12--fixed-point-quantization-biquads-cordic)
13. [Chapter 13 — Sensor drivers: sign, buses, pull-ups](#chapter-13--sensor-drivers-sign-buses-pull-ups)
14. [Chapter 14 — Scheduling analysis and tick arithmetic](#chapter-14--scheduling-analysis-and-tick-arithmetic)
15. [Chapter 15 — The capstone as a control loop](#chapter-15--the-capstone-as-a-control-loop)
16. [Further reading](#further-reading)

---

## Chapter 1 — Integers are the ring Z/2ⁿ

### Theory

An unsigned `uN` is the ring Z/2ⁿZ with representatives `0..2ⁿ`. A
two's-complement `iN` is **the same ring** with representatives
`-2ⁿ⁻¹..2ⁿ⁻¹`. Addition, subtraction and multiplication are ring operations,
so they produce identical bit patterns for both interpretations; that is why
a CPU has one `ADD` and one `MUL` (low half). Only the operations that are
*not* ring operations care about signedness: comparison, division, right
shift, widening, and the high half of a product (`UMULL` vs `SMULL`).

Rust's contract: in debug builds arithmetic overflow panics, in release it
wraps (two's complement). Firmware should not rely on either default; it
should state the policy with `wrapping_*`, `checked_*`, `saturating_*` or
`overflowing_*`. Two consequences of the ring structure are worth knowing:

- **Jackson's rule.** If the *final* value of a chain of additions fits in
  the type, wrapping intermediates are harmless: reduction mod 2ⁿ is a ring
  homomorphism, and it is injective on the representable range. An FIR
  accumulator may therefore overflow transiently. A recursive filter state
  may not: wrap-around there is a sign flip of full-scale magnitude fed
  back into the loop, which produces large-amplitude *overflow
  oscillations*. Saturation turns the catastrophe into a bounded clipping
  nonlinearity.
- **Units and inverses.** The units of Z/2ⁿ are the odd numbers. Their
  inverses come from Newton's iteration for 1/a, `x ← x(2 − a·x)`, run in
  the 2-adic metric, where "small" means "divisible by a high power of 2".
  If `a·x = 1 + 2ᵐe` then `a·x' = 1 − 2²ᵐe²`, so the number of correct low
  bits doubles per step: quadratic convergence, exactly as over the reals.
  Every odd square is 1 mod 8, so `x₀ = a` starts with at least 3 bits.

**Division by a constant.** Cortex-M0/M0+ have no divide instruction (M3
and M4 have `UDIV` at 2–12 cycles). Compilers replace `x / d` with a
multiply-high and shift (Granlund–Montgomery): `x/d = ⌊x·m / 2^(N+s)⌋` with
`m = ⌈2^(N+s)/d⌉`. For `d = 10`, `N = 32`, `s = 3`: `m = 0xCCCC_CCCD` and
`10m − 2³⁵ = 2`, so `x·m/2³⁵ = x/10 + 2x/(10·2³⁵)`. The error term is below
`2·2³²/(10·2³⁵) = 1/40`, while the fractional part of `x/10` is at most
`9/10`; since `9/10 + 1/40 < 1` the floor never changes. That is a complete
proof for all 2³² inputs, which the example spot-checks with a million
random values; the 16-bit variant it checks exhaustively.

### Worked example

```rust
fn inverse_mod_2_32(a: u32) -> (u32, Vec<u32>) {
    let mut x = a;                                   // ≥ 3 correct bits
    let mut bits = vec![correct_bits(a, x)];
    while a.wrapping_mul(x) != 1 {
        x = x.wrapping_mul(2u32.wrapping_sub(a.wrapping_mul(x)));
        bits.push(correct_bits(a, x));
    }
    (x, bits)
}
fn div10_u32(x: u32) -> u32 { ((x as u64 * 0xCCCC_CCCD) >> 35) as u32 }
```

```text
inverse of 0xdeadbeef mod 2^32 = 0x904b300f
correct low bits after each Newton step: [5, 10, 20, 32]
x/10 == (x*52429)>>19 for all 65536 u16: true
x/10 == (x*0xCCCCCCCD)>>35 on 1e6 random u32 + edges: true
i16 30000 + 10000: wrapping -25536, saturating 32767, checked None
```

This particular `a` happened to start with 5 correct bits instead of the
guaranteed 3, and the doubling 5 → 10 → 20 → 32 is visible.

### Exercises

1. Prove Jackson's rule for a sum of `i16` values whose final result lies in
   `i16`'s range.
2. Find the multiply-shift pair for `x / 3` over all `u32`.
3. Show that `x₀ = (3·a) ^ 2` is correct to 5 bits for every odd `a`, saving
   one Newton step.
4. What are `(-1i8) as u32`, `300i32 as u8`, and `f32::NAN as u8`?

<details><summary>Answers</summary>

1. Let φ: Z → Z/2¹⁶ be reduction. Wrapping addition computes φ(Σxᵢ) because
   φ is a homomorphism. The map from the i16 range to Z/2¹⁶ is a bijection,
   so if Σxᵢ lies in that range, the representative of φ(Σxᵢ) *is* Σxᵢ.
2. `m = 0xAAAA_AAAB`, shift 33: `3m − 2³³ = 1`, so the error term is
   x/(3·2³³) < 1/6, while the fractional part of x/3 is at most 2/3, and
   2/3 + 1/6 < 1.
3. Check all 16 odd residues mod 32; the low 5 bits of `x₀·a` are 1 in every
   case. Then 5 → 10 → 20 → 40 bits: three steps instead of four.
4. `0xFFFF_FFFF` (sign-extend, then reinterpret), `44` (truncate mod 256),
   `0` (float-to-int casts saturate, and NaN maps to 0).

</details>

### Test sketch

```text
test inverse_is_inverse:     for a in odd sample: assert a.wrapping_mul(inverse(a)) == 1
test newton_doubles_bits:    assert bits[k+1] >= min(2*bits[k], 32)
test div10_exhaustive_u16:   for x in 0..=u16::MAX: assert div10_u16(x) == x / 10
test div10_u32_sampled:      for x in edges ∪ 1e6 random: assert div10_u32(x) == x / 10
```

---

## Chapter 2 — Ownership as a resource logic

### Theory

In **linear logic** a hypothesis must be used exactly once: no
*contraction* (duplicating it) and no *weakening* (discarding it). Rust's
move semantics are **affine**: contraction is forbidden unless the type is
`Copy`, but weakening is allowed, since you may drop a value. That is the right
logic for hardware handles: the `DmaBuffer`, the `Pin<Output>`, the
`Peripherals` struct are *capabilities*. Holding the value is permission to
use the resource, and the type system guarantees there is never a second
copy of the permission.

Affine is weaker than linear in one important way: **destructors are not
guaranteed to run.** `std::mem::forget` is safe (as are `Rc` cycles), so
"cleanup in `Drop`" cannot carry a *soundness* argument. This was learned
the hard way in 2015, when a scoped-thread API that relied on its guard's
destructor was found unsound and removed before Rust 1.0. The embedded
casualty is DMA: an API that stops the DMA engine in `Drop` of a transfer
guard lets safe code `forget` the guard, free the buffer, and leave the
hardware writing into reused memory. Sound DMA APIs instead *move* the
buffer into the transfer (`&'static mut [u8]` or an owned buffer type) and
hand it back from `wait()`. Forgetting the transfer then leaks the buffer
forever, which is safe.

**Borrowing is a compile-time readers–writer lock.** At every program point,
each place has either any number of live shared loans or exactly one unique
loan. "Acquire" is creating the reference; "release" is its last use
(non-lexical lifetimes end a borrow at its last use, not at the closing
brace). No lock word exists at run time, because the proof is done on the
control-flow graph. The payoff goes beyond the absence of data races: a
`&mut T` is known not to alias, so LLVM receives `noalias` and can keep
values in registers across stores, which C can only claim with `restrict`.
The operational model of what unsafe code may do with these guarantees is
*Stacked Borrows* (Jung et al., 2020) and its successor Tree Borrows.

`RefCell` is the same discipline checked **at run time**: one `isize` flag
(n > 0 readers, −1 writer), a branch per borrow, and a panic (or `Err` from
`try_borrow*`) instead of a compile error. `Cell`, `RefCell`, atomics and
`Mutex` are all built on `UnsafeCell`, the one primitive that permits
mutation through `&`.

Two drop-order facts experts get wrong: **locals** drop in reverse
declaration order (LIFO, like a stack of acquired resources), but **struct
fields** drop in *declaration* order.

### Worked example

```rust
static PERIPHERALS_TAKEN: AtomicBool = AtomicBool::new(false);
impl Peripherals {
    fn take() -> Option<Peripherals> {
        if PERIPHERALS_TAKEN.swap(true, Ordering::AcqRel) { None }
        else { Some(Peripherals { _private: () }) }
    }
}
// ...
{
    let _a = Guard { name: "uart-clock", log: &log };
    let _b = Guard { name: "spi-clock", log: &log };
    let leaked = Guard { name: "adc-clock", log: &log };
    std::mem::forget(leaked);
}
```

```text
Peripherals::take() -> Some, again -> None
drop log (adc-clock was mem::forget-ed): ["spi-clock", "uart-clock"]
RefCell: write while 2 readers -> false, after readers gone -> true, read while writer -> false
```

### Exercises

1. Why must `take()` use `swap` rather than `load` followed by `store`?
2. Sketch a DMA transfer API that stays sound if the user calls
   `mem::forget` on the transfer object.
3. A struct has fields `clock: ClockGuard` then `uart: Uart`. Which drops
   first, and is that the order you want?

<details><summary>Answers</summary>

1. Two contexts (main and an ISR, or two cores) could both `load` false
   before either `store`s true: a check-then-act race. `swap` is one atomic
   read-modify-write. On Cortex-M0, which has no atomic RMW, PACs do it
   inside a critical section.
2. `fn start(self, buf: B) -> Transfer<B>` with `B: 'static` owning the
   memory; `Transfer::wait(self) -> (B, Channel)`. Forget the transfer and the
   buffer is never returned, so it can never be reused while DMA writes it.
3. `clock` drops first (declaration order), so the UART is torn down with
   its clock already off. Declare `uart` first, or drop explicitly.

</details>

### Test sketch

```text
test take_is_once:          assert take().is_some(); assert take().is_none()
test drop_order_lifo:       given guards a, b in scope; when scope ends; then log == [b, a]
test forget_skips_drop:     given forget(g); then log does not contain g
test refcell_rw_discipline: given two borrow(); then try_borrow_mut() is Err
```

---

## Chapter 3 — Algebraic data types and niches

### Theory

Structs are **product types** and enums are **sum types**, and cardinalities
follow the algebra: |A × B| = |A|·|B|, |A + B| = |A| + |B|, |A → B| = |B|^|A|,
`()` is 1 and the never type `!` (or `Infallible`) is 0. Hence
`Option<T> ≅ 1 + T`, `Result<T, E> ≅ T + E`, and `Result<T, Infallible> ≅ T`.
The information content is log₂|T| bits; the layout rounds that up to bytes
and alignment.

A **niche** is a bit pattern that is invalid for a type: 254 of a `bool`'s
256 byte values, the surrogate range and everything above `0x10FFFF` for
`char`, null for references and `Box`, zero for `NonZero*`, and the unused
discriminants of an enum. The compiler stores the tag of an enclosing enum
in a niche, so the sum costs no extra space. Only a few of these layouts
are **guaranteed** (they matter for FFI): `Option<&T>`, `Option<&mut T>`,
`Option<Box<T>>`, `Option<NonNull<T>>`, `Option<fn()>` and
`Option<NonZero*>` have the size and ABI of the inner type. Everything else
is a compiler choice under `repr(Rust)`.

Reading the measured table: `Option<u16>` is 4 bytes because `u16` has no
invalid value, so a tag is needed and alignment pads it. `Option<NonZeroU16>`
uses 0 as `None` and stays at 2. `Result<(), AdcError>` is 1 byte:
`AdcError` uses discriminants 0 and 1, and `Ok(())` takes 2. `ParserState`
is a tag byte plus the `u8` counter, and `Option<ParserState>` fits in the
tag's unused values.

"Make illegal states unrepresentable" has a quantitative reading: the type's
cardinality should equal the number of reachable states. `ParserState` has
1 + 1 + 256 + 1 = 259 values but only 16 reachable payload counts. Tightening
it to an enum of 1..=16 would make the parser's invariant a type fact, at
the cost of conversions. Exhaustiveness checking is a decision procedure
over pattern matrices (Maranget, 2007); it is what makes "add a variant, let
the compiler list every `match` to fix" work.

For register fields, `#[repr(u8)]` enums plus `TryFrom<u8>` give a decoding
step that is total: undefined encodings become an `Err`, never a silently
wrong variant.

### Worked example

```rust
macro_rules! sz { ($t:ty) => { (stringify!($t), size_of::<$t>()) }; }
let rows = [sz!(bool), sz!(Option<bool>), sz!(Option<Option<bool>>), /* ... */];
c.check("Option<&T> is pointer-sized", size_of::<Option<&u8>>() == size_of::<&u8>());
```

```text
  bool                     1 B
  Option<bool>             1 B
  Option<Option<bool>>     1 B
  u16                      2 B
  Option<u16>              4 B
  Option<NonZeroU16>       2 B
  &u8                      8 B
  Option<&u8>              8 B
  Option<Box<u32>>         8 B
  char                     4 B
  Option<char>             4 B
  Result<u16, AdcError>    4 B
  Result<(), AdcError>     1 B
  Command                  3 B
  ParserState              2 B
  Option<ParserState>      2 B
  |ParserState| = 1 + 1 + 256 + 1 = 259 values (only 16 Payload values reachable)
```

Only the guaranteed rows are asserted. The rest are printed and may change
between compiler versions. Pointer sizes are those of the 64-bit host; on a
Cortex-M they are 4.

### Exercises

1. Predict `size_of::<Option<Option<NonZeroU8>>>()`.
2. Why does `Result<u32, Infallible>` have the size of `u32`?
3. Design a `Duty` type that can only hold 0..=100. What is
   `size_of::<Option<Duty>>()` on stable Rust, and why?

<details><summary>Answers</summary>

1. 2. `NonZeroU8` has exactly one niche (0), which the inner `Option` uses;
   the outer one needs a tag.
2. `Infallible` has no values, so the `Err` arm has cardinality 0 and needs
   no tag: T + 0 = T.
3. A newtype `struct Duty(u8)` with a private field and a checked
   constructor. `Option<Duty>` is 2 bytes: stable Rust has no user-facing way
   to declare that 101..=255 are invalid, so the compiler sees no niche.

</details>

### Test sketch

```text
test guaranteed_niches:
    assert size_of::<Option<&T>>() == size_of::<&T>()
    assert size_of::<Option<NonZeroU16>>() == 2
test register_decode_total:
    for b in 0..=255u8: assert Mode::try_from(b).is_ok() == (b in documented encodings)
```

---

## Chapter 4 — Traits, vtables and fat pointers

### Theory

A trait object `dyn Sensor` is an **existential type**, ∃T: Sensor. T: "some
type that implements `Sensor`, I won't say which". A reference to it is a
**fat pointer**, (data pointer, vtable pointer), measured below at 16 bytes
on the 64-bit host (8 on a 32-bit MCU). The vtable is a static table in flash
(`.rodata`): the drop glue, size, alignment, then one function pointer per
method. There is one vtable per (type, trait) pair, emitted only if the pair
is used as `dyn`.

The direct cost of a `dyn` call is one load plus an indirect branch; on an
in-order Cortex-M3/M4 without a branch-target buffer that is a pipeline
refill of a few cycles. The **real** cost is that the callee is opaque, so
the optimizer cannot inline it, propagate constants into it, or vectorize
across it. A trait is *dyn-compatible* (formerly "object safe") when every
method can be called through such a pointer: no generic methods, no `Self`
by value in return position, unless the method is fenced off with
`where Self: Sized`.

For a **closed** set of implementors there is a third option, *enum
dispatch*: an `enum` with one variant per type and a `match` in each method.
That is a jump table or compare chain, fully inlinable, with no vtable and no
indirection, and the right choice for firmware's fixed sensor banks.

| Mechanism | Dispatch | Code size | Inlining | Open set? |
|---|---|---|---|---|
| `fn f<S: Sensor>` | static | one copy per type | yes | yes |
| `fn f(&mut dyn Sensor)` | vtable | one copy | no | yes |
| `enum AnySensor` + `match` | jump table | one copy | yes | no |

### Worked example

Three unrelated `Sensor` implementors, summed through a generic function and
through a `dyn` function over a stack array `[&mut dyn Sensor; 3]` (no
heap):

```rust
fn total_static<S: Sensor>(s: &mut S, n: u32) -> i64 { (0..n).map(|_| s.read() as i64).sum() }
fn total_dyn(s: &mut dyn Sensor, n: u32) -> i64      { (0..n).map(|_| s.read() as i64).sum() }
```

```text
size_of &Thermistor = 8, &dyn Sensor = 16, Box<dyn Sensor> = 16
  thermistor     static sum  2115150   dyn sum  2115150
  potentiometer  static sum    51200   dyn sum    51200
  noisy-adc      static sum   204744   dyn sum   204744
```

### Exercises

1. Rewrite the sensor bank with enum dispatch. What happens at compile time
   when someone adds a fourth sensor type?
2. Why can't `fn read_as<T: From<i32>>(&mut self) -> T` appear in a trait
   used as `dyn`?
3. How much flash do the vtables of Chapter 4's sensor bank cost on a
   32-bit MCU?

<details><summary>Answers</summary>

1. Every `match` on the enum fails to compile until it handles the new
   variant, which is the open/closed trade-off in reverse.
2. A generic method has one instantiation per `T`; the vtable would need
   infinitely many entries. Add `where Self: Sized` to keep it off the
   vtable.
3. Two types × (3 header words + 3 methods) × 4 bytes = 48 bytes, plus the
   methods' code, which is shared with any static uses.

</details>

### Test sketch

```text
test dispatch_equivalence:  given identical fresh sensors; assert total_static(s1, n) == total_dyn(s2, n)
test fat_pointer_size:      assert size_of::<&dyn Sensor>() == 2 * size_of::<usize>()
test default_method_used:   given type without unit(); assert s.unit() == "raw"
```

---

## Chapter 5 — Volatile semantics and MMIO

### Theory

Compilers optimize under the **as-if rule**: only observable behavior must
be preserved, and ordinary memory accesses are not observable. So stores
are merged, loads are hoisted out of loops, and dead stores are deleted. A
**volatile** access is defined to be observable: it is emitted exactly once,
with exactly the requested width, and in program order *relative to other
volatile accesses*. That is all. Volatile does **not**:

- make an access atomic (a 64-bit volatile access can tear on a 32-bit bus);
- order it against ordinary loads and stores (use `compiler_fence`, or
  atomics);
- order it in *hardware*. On a Cortex-M7 with a write buffer and caches, a
  register write followed by an exception return can retire too late and
  re-trigger the interrupt. Firmware inserts `DSB` after clearing a pending
  flag for exactly this reason.

Rust has no `volatile` type qualifier. It has `ptr::read_volatile` and
`ptr::write_volatile` on raw pointers. Register blocks are usually modelled
as `#[repr(C)]` structs of `UnsafeCell`-based cells. There is a known
subtlety: a Rust *reference* is marked `dereferenceable`, which in principle
allows LLVM to insert a speculative load. That is harmless for RAM but not
for a read-to-clear FIFO register. svd2rust-generated PACs accept references
to `VolatileCell`; newer designs pass raw pointers only. The simulation below
uses the reference style, like most PACs.

**Read-modify-write is not atomic.** `ODR |= 1 << 5` compiles to
`LDR; ORR; STR`. An interrupt between the `LDR` and the `STR` that modifies
the same register has its update overwritten by stale bits: a lost update.
The silicon remedies avoid the CPU-side read entirely:

- **BSRR**: a write-only register whose low half sets and high half resets
  ODR bits in one bus transaction (set wins if both are given).
- **Bit-banding** (Cortex-M3/M4): every bit of the peripheral region has
  its own word alias at `0x4200_0000 + (addr − 0x4000_0000)·32 + bit·4`, so
  writing the alias is a single atomic bit update.
- A critical section (Chapter 9) or `LDREX/STREX` for registers without
  hardware support.

**Fields as types.** A const-generic `Field<SHIFT, WIDTH>` computes its mask
in a `const` block with an `assert!`, so an out-of-range field is a
compile-time (post-monomorphization) error. It also fixes a latent edge case
in the course's `read_field`: `(1 << width) − 1` overflows for `width == 32`
(a panic in debug, a zero mask in release), whereas
`u32::MAX >> (32 − WIDTH)` is exact for 1..=32.

### Worked example

```rust
#[repr(C)]
struct GpioRegs { moder: Reg, otyper: Reg, ospeedr: Reg, pupdr: Reg,
                  idr: Reg, odr: Reg, bsrr: Reg, lckr: Reg }

let snapshot = gpio.odr.read();      // main: LDR
gpio.odr.modify(|v| v | 1 << 3);     // ISR fires here: its own RMW
gpio.odr.write(snapshot | 1 << 5);   // main: ORR + STR with stale bits
// versus
gpio.hw_bsrr_write(1 << 5);          // main
gpio.hw_bsrr_write(1 << 3);          // ISR
```

```text
register offsets: MODER@0x00 IDR@0x10 ODR@0x14 BSRR@0x18 LCKR@0x1c
ODR after interleaved RMW: 0b100000 (PA3 lost); via BSRR: 0b101000; reset PA3 -> 0b100000
typed fields: cr1 = 0b10100001, prescaler = 10, mask = 0x00f0; WholeWord mask = 0xffffffff
```

The offsets match the STM32 GPIO register map, checked with `offset_of!`.

### Exercises

1. Compute the bit-band alias address of bit 5 of `0x4002_0014`
   (GPIOA→ODR on an STM32F4).
2. Two consecutive `write_volatile(p, 0)` calls: may the compiler merge
   them? Why is that the behavior you want for a FIFO data register?
3. `type Bad = Field<30, 4>;` compiles. When does it fail, and why then?

<details><summary>Answers</summary>

1. `0x4200_0000 + 0x2_0014·32 + 5·4 = 0x4240_0294`.
2. No: each volatile access is observable. Writing a FIFO twice pushes two
   entries.
3. When `Bad::MASK` is first used: the `const` block is evaluated per
   instantiation (post-monomorphization), and its `assert!` fails during
   compilation.

</details>

### Test sketch

```text
test register_map_offsets:   assert offset_of!(GpioRegs, odr) == 0x14; assert size_of::<GpioRegs>() == 32
test rmw_race_loses_update:  interleave read/ISR-modify/write; assert odr == 1<<5
test bsrr_is_race_free:      two bsrr writes in any order; assert odr == (1<<5)|(1<<3)
test field_roundtrip:        for v in 0..16: assert Prescaler::get(Prescaler::set(r, v)) == v and other bits unchanged
```

---

## Chapter 6 — Zero-sized types and type-state

### Theory

A unit struct such as `struct Enabled;` has one value and therefore carries
log₂ 1 = 0 bits: `size_of` is 0, and so is `[Enabled; 1024]`. `PhantomData<S>`
is a zero-sized field that tells the compiler the struct *logically* contains
an `S`. That affects variance, drop checking and the auto traits (`Send`,
`Sync`). `PhantomData<*const ()>` is the idiom for making a token `!Send`, as
Chapter 9's `CriticalSection` is.

**Type-state** (Strom & Yemini, 1986) encodes a finite automaton
(Q, Σ, δ, q₀) in types:

- Q: the marker types, behind a **sealed** trait so no outside code can add
  a state.
- δ: methods `fn(self) -> Uart<Q'>`, one `impl` block per source state.
  A missing transition is a missing method.
- q₀: the only constructor (`take()`) returns `Uart<Disabled>`.

Because transitions consume `self` and ownership is affine (Chapter 2), the
old state is unusable after a transition. At every program point the static
type of the handle *is* the automaton's current state, and type checking
proves that every call sequence in the program is a word the automaton
accepts. The run-time representation is just the payload (`baud`, `sent`):
the state costs zero bytes and the `to()` conversion compiles to nothing.

The limit: states must be known statically. A transition whose outcome
depends on run-time data returns a sum type:
`fn try_enable(self) -> Result<Uart<Enabled>, (Uart<Configured>, Error)>`.
The error path hands ownership back. When the state truly is dynamic
(chosen from a config file), erase it into an enum (`into_dynamic()`) and
check at run time, which is the same move as `dyn` versus generics.

### Worked example

```rust
impl Uart<Disabled>   { pub fn configure(self, baud: u32) -> Uart<Configured> { ... } }
impl Uart<Configured> { pub fn enable(self) -> Uart<Enabled> { ... } }
impl Uart<Enabled>    { pub fn write(&mut self, bytes: &[u8]) { ... }
                        pub fn disable(self) -> Uart<Disabled> { ... } }

let mut u = Uart::<Disabled>::take().configure(115_200).enable();
u.write(b"hello");
// u.configure(9600);  // ERROR: no method `configure` on Uart<Enabled>
```

```text
transitions: Disabled -> Configured -> Enabled -> Disabled
sent 5 bytes at 115200 baud 8N1 = 434.0 us on the wire
size_of: Disabled=0 Uart<Disabled>=8 Uart<Configured>=8 Uart<Enabled>=8 [Enabled; 1024]=0
```

### Exercises

1. Add a fallible `enable` for baud rates the clock tree cannot produce.
   Write its signature.
2. With `Pin<Mode<Pull>>` (modes Input/Output, pulls Up/Down/Floating),
   how many types exist and how many `impl` blocks do you need for
   `into_push_pull_output` from every input?
3. `PhantomData<S>` makes `Uart<S>: Send` only if `S: Send`. Is that the
   intent? What does `PhantomData<fn() -> S>` change?

<details><summary>Answers</summary>

1. `fn enable(self) -> Result<Uart<Enabled>, (Uart<Configured>, BaudError)>`.
   Returning the handle on error is what keeps ownership affine.
2. 2 × 3 = 6 types. A single generic `impl<P: PullMode> Pin<Input<P>>`
   covers all three inputs.
3. State markers carry no data, so their auto traits should not matter.
   `PhantomData<fn() -> S>` is always `Send + Sync` and covariant in `S`, so
   the state no longer leaks into those properties.

</details>

### Test sketch

```text
test happy_path_trace:   assert trace == [Disabled, Configured, Enabled, Disabled]
test zero_cost:          assert size_of::<Uart<Enabled>>() == size_of::<Payload>()
compile_fail test:       "Uart::<Disabled>::take().write(b\"x\")" must not compile   (trybuild / doctest)
```

---

## Chapter 7 — Monomorphization vs `dyn`

### Theory

`fn blink<P: OutputPin>` is **universally** quantified (∀P: OutputPin) and
resolved at compile time: the compiler emits one specialized copy per
concrete `P`. Each copy is inlinable and constant-folded, and an adapter
like `Inverted<Inverted<P>>` collapses to nothing. The price is code size,
O(#instantiations × body size), and flash is the scarcest resource on many
MCUs. `dyn` is the **existential** counterpart: one copy, called through a
vtable.

Standard tactics for keeping generic code small:

- **Outlining**: a thin generic shim converts to a concrete type and calls
  one non-generic body (`fn write<B: AsRef<[u8]>>(b: B) { write_inner(b.as_ref()) }`).
- **Measure it**: `cargo size`/`cargo bloat` list the instantiations.
  The `-Os`/`-Oz` profiles trade inlining for size.

**Parametricity** (Wadler, "Theorems for free!") explains why the driver
pattern is safe to reuse: `Led<P>` can only touch `P` through the
`OutputPin` methods, so its behavior is fully determined by the sequence of
calls it makes. A `RecordingPin` that logs those calls is therefore a
*complete* observation of the driver, which is why host-side testing of
`embedded-hal` drivers works.

### Worked example

Four implementors of one trait: a simulated GPIO bit, a relay, an
active-low adapter that wraps *any* pin, and a recording test double.

```rust
struct Inverted<P: OutputPin>(P);
impl<P: OutputPin> OutputPin for Inverted<P> {
    fn set_high(&mut self) { self.0.set_low(); }
    fn set_low(&mut self)  { self.0.set_high(); }
    fn is_high(&self) -> bool { !self.0.is_high() }
}
let addrs = [blink::<GpioPin> as *const () as usize, blink::<RelayChannel> as *const () as usize,
             blink::<RecordingPin> as *const () as usize, blink::<Inverted<RecordingPin>> as *const () as usize];
```

```text
recorded: plain 101010  Inverted 010101  Inverted<Inverted> (via dyn) 101010
relay clicks after 4 blinks: 8; gpio ODR = 0b100000
blink::<P> instantiations: 4 distinct code addresses; blink_dyn: 1
size_of GpioPin = 8, Inverted<Inverted<GpioPin>> = 8 (adapters are free)
```

### Exercises

1. How many copies of `Led::on`, `Led::off` and `Led::toggle` does
   `src/main.rs` instantiate?
2. Outline a generic `spi_write<B: AsRef<[u8]>>` so that only one copy of
   the bit-banging loop exists.
3. Show from the trait's methods alone that `Inverted<Inverted<P>>` is
   observationally equal to `P`.

<details><summary>Answers</summary>

1. `Led` is used with `Pin<Output>` (status LED, heater) and `RelayChannel`
   (pump indicator, pump): two copies each of `on` and `off`. `toggle` is
   only called on the GPIO LED, so it has one copy.
2. `fn spi_write<B: AsRef<[u8]>>(b: B) { spi_write_bytes(b.as_ref()) }`
   with the loop in the non-generic `spi_write_bytes(&[u8])`.
3. Each method of the outer adapter calls the dual method of the inner one;
   two duals compose to the identity, and `is_high` negates twice.

</details>

### Test sketch

```text
test inverted_trace:       blink(Inverted(rec), 3); assert trace == [0,1,0,1,0,1]
test double_inversion:     assert trace(Inverted(Inverted(rec))) == trace(rec)
test relay_counts_edges:   blink(relay, 4); assert relay.clicks == 8
test adapter_zero_cost:    assert size_of::<Inverted<Inverted<GpioPin>>>() == size_of::<GpioPin>()
```

---

## Chapter 8 — A lock-free SPSC queue

### Theory

The course's `RingBuffer` stores `(head, len)`. Both `push` and `pop` write
`len`, so splitting it between an ISR and `main` needs mutual exclusion, and
the type system enforces that with `&mut self`. The lock-free single-producer
single-consumer queue (Lamport, 1983) instead gives each side **exclusive
write ownership of one index**:

- `tail` is written only by the producer, `head` only by the consumer;
- both are **free-running** counters mod 2^w, and the slot is
  `index & (N − 1)`;
- occupancy = `tail − head` (wrapping), so empty ⇔ equal and
  full ⇔ difference = N. No slot is wasted, unlike the classic
  `(tail + 1) % N == head` test.

`N` must be a power of two so that `index mod N` stays continuous when the
counter wraps at 2^w (the example starts the indices at `usize::MAX − 2` to
exercise exactly that). Each operation is a bounded number of loads and
stores, so the queue is **wait-free**, and it needs *no read-modify-write
instruction*: it works on a Cortex-M0, which has no `LDREX/STREX`.

**The happens-before argument.** Write *W* for the producer's slot write and
*R* for the consumer's slot read of the same element.

1. Producer: `W` is sequenced before `tail.store(t+1, Release)`.
2. Consumer: `tail.load(Acquire)` reads `t+1`, so the Release store
   *synchronizes-with* the Acquire load, and that load is sequenced before
   `R`.
3. Therefore `W` happens-before `R`: the consumer sees the complete element.
4. Symmetrically, the consumer's `R` is sequenced before
   `head.store(h+1, Release)`, and the producer's `head.load(Acquire)` that
   observes it happens-before the producer *reuses* the slot. So `R`
   happens-before the next `W'` to that slot.

Every pair of conflicting slot accesses is ordered by happens-before, so
there is no data race, and the `unsafe` blocks are justified. Loads of one's
*own* index can be `Relaxed`: the only writer is the same thread, and
modification-order coherence gives it its latest value.

**What testing cannot show.** On x86 (TSO) Acquire and Release compile to
plain `MOV`, so the threaded test below would pass even with `Relaxed`
everywhere, apart from compiler reordering. On ARMv7-M, Rust emits `DMB`
around Acquire/Release accesses. On a single-core Cortex-M4 where the
producer is an ISR, a `compiler_fence` would suffice; on a Cortex-M7 or a
dual-core part (RP2040, ESP32) the hardware barrier is load-bearing. Tools
that *do* catch a missing ordering: the `loom` model checker and Miri's
weak-memory emulation.

**Sizing.** Deterministic arrivals at rate λ and a consumer that can be
absent for time S require N ≥ ⌈λS⌉. In general, Little's law L = λW links
mean occupancy to mean residence time.

### Worked example

```rust
fn push(&mut self, v: u32) -> Result<(), u32> {
    let tail = self.q.tail.load(Ordering::Relaxed);   // we own tail
    let head = self.q.head.load(Ordering::Acquire);   // consumer finished with slot
    if tail.wrapping_sub(head) == N { return Err(v); }
    unsafe { *self.q.buf[tail & Spsc::<N>::MASK].get() = v };
    self.q.tail.store(tail.wrapping_add(1), Ordering::Release); // publish
    Ok(())
}
```

`split(&mut self) -> (Producer, Consumer)` makes "single producer, single
consumer" an ownership fact: each handle is affine, and the `&mut` borrow
proves no third handle exists.

```text
pushes into N=4 from usize::MAX-2: [true, true, true, true, false]; pops [Some(10), Some(11)]; refill [true, true]; drain [12, 13, 20, 21]
threaded: 2000000 items, in order = true, sum = 1999999000000 (expected 1999999000000)
UART 115200 8N1: 86.81 us/byte; 1 ms stall needs 12 slots (simulated peak 12) -> use 16
```

### Exercises

1. Show what breaks with N = 3 and free-running `u8` indices at the wrap
   from 255 to 0.
2. The producer is a UART RX ISR on a single-core Cortex-M4. Which orderings
   are strictly necessary, and what does each compile to?
3. Batch the consumer: read `tail` once, drain k items, then store `head`
   once. Re-do the happens-before argument.

<details><summary>Answers</summary>

1. 255 mod 3 = 0 and 256 mod 3 = 1, but the wrapped index 0 maps to slot 0
   again: two consecutive elements land in the same slot.
2. Compiler ordering only: the slot write must not sink below the `tail`
   store. Acquire/Release give that (with a `DMB` each, a few cycles);
   `compiler_fence` gives it for free on a single in-order core.
3. Unchanged: all k reads are sequenced before the single Release store, and
   all were made visible by the single Acquire load.

</details>

### Test sketch

```text
test fifo_and_full:       push 5 into N=4 → [ok,ok,ok,ok,Err]; pops in order
test index_wrap:          start indices at usize::MAX-2; push/pop across the wrap; FIFO preserved
test threaded_stress:     2e6 items through N=64 with real threads; assert order and sum
test model_check (loom):  all interleavings of 3 pushes / 3 pops, no data race reported
```

---

## Chapter 9 — Interrupt latency and critical sections

### Theory

Interrupt latency, from request to the first ISR instruction, is a sum:

1. **Hardware entry**: on Cortex-M3/M4, 12 cycles with zero-wait-state
   memory (the core stacks 8 registers while fetching the vector).
   Cortex-M0 takes 16 and M0+ 15. Back-to-back interrupts *tail-chain* in 6.
2. **Masking**: a request that arrives inside a `PRIMASK` critical section
   waits for the section to end. The worst case is the longest section in
   the system.
3. **Interference** from higher-priority handlers (Chapter 14's analysis
   applies unchanged).
4. Memory wait states and long instructions. `LDM/STM` are interruptible
   and continuable, which keeps them out of the worst case.

The **mean** masking delay has a classic subtlety. A request arriving
uniformly in time lands in a section of length L with probability L/P (P =
loop period), not with probability 1/(number of sections). Longer sections
are *size-biased*. Given that it lands there, the residual wait is uniform
on [0, L] with mean L/2. So

  E[wait] = Σᵢ (Lᵢ/P)(Lᵢ/2) = Σᵢ Lᵢ² / (2P),

the **inspection paradox** (the waiting-time paradox of renewal theory). It
is quadratic in L, so one long critical section hurts far more than many
short ones of the same total length.

**Why latency jitter matters to a signal-processing person.** If an ISR
starts an ADC conversion, the sampling instant inherits the latency jitter
σₜ. For a sine at frequency f this jitter alone limits the SNR to
−20 log₁₀(2π f σₜ). Hence the production pattern: a timer triggers the ADC
in hardware, DMA moves the samples, and the CPU's latency no longer affects
sampling.

**Masking less.** `BASEPRI` (ARMv7-M) masks only priorities below a
threshold, so unrelated high-priority handlers keep their latency. RTIC
implements Baker's **Stack Resource Policy** this way: each shared resource
gets a ceiling equal to the highest priority of its users, and locking
raises `BASEPRI` to that ceiling. This bounds blocking to one critical
section, prevents deadlock, and lets all tasks share one stack.

**The token pattern.** `interrupt::free(|cs| ...)` passes a zero-sized,
`!Send` `&CriticalSection` whose lifetime bounds every borrow of a
`Mutex<T>`. Data is reachable only *inside* the section; the type system
does what code review cannot. `free` must **save and restore** PRIMASK
rather than blindly re-enabling: the C idiom
`__disable_irq(); ... __enable_irq();` silently re-enables interrupts inside
an outer critical section when nested.

### Worked example

```rust
pub fn free<R>(f: impl FnOnce(&CriticalSection) -> R) -> R {
    let was = PRIMASK.swap(true, Ordering::SeqCst);
    let r = f(&CriticalSection { _not_send: PhantomData });
    PRIMASK.store(was, Ordering::SeqCst);
    r
}
```

A Monte-Carlo run puts one critical section of length L in a 1000-cycle
loop and fires 400 000 uniformly timed requests:

```text
naive nested enable leaves outer masked: false; free() nested: true; after: false
Mutex<RefCell<u32>> after 5 critical sections: 5; size_of CriticalSection = 0
  CS length | max latency | mean latency | predicted mean 12 + L^2/(2P)
          0 |        12.0 |        12.00 |      12.00
         40 |        52.0 |        12.81 |      12.80
        200 |       212.0 |        31.99 |      32.00
```

The worst case is entry + L, and the mean follows the L²/(2P) law.

### Exercises

1. An ISR must start within 5 µs on a 72 MHz Cortex-M3. What is the longest
   permissible critical section?
2. Why can't a `BASEPRI` lock leave the ISR that shares the resource
   unmasked?
3. Derive the mean masking delay for two sections L₁ and L₂ in period P,
   and show that splitting one section of length L into two of L/2 halves
   it.

<details><summary>Answers</summary>

1. 5 µs × 72 MHz = 360 cycles; minus 12 for entry leaves 348 cycles, minus
   any higher-priority interference.
2. The lock must exclude every user of the resource, so the ceiling is at
   least that ISR's priority. That is the SRP rule.
3. (L₁² + L₂²)/(2P). With L₁ = L₂ = L/2 this is (L²/2)/(2P), half of
   L²/(2P).

</details>

### Test sketch

```text
test nested_free_restores:   free(|_| { free(|_| ()); assert masked() }); assert !masked()
test token_is_zst:           assert size_of::<CriticalSection>() == 0
test latency_worst_case:     simulate; assert max == ENTRY + L_max
test latency_mean:           assert |mean − (ENTRY + ΣL²/2P)| < 2 %
```

---

## Chapter 10 — Debouncing as filtering plus hysteresis

### Theory

A bouncing contact is a binary signal corrupted by **burst noise** at the
transitions (typically well under 10 ms, occasionally much longer) and,
with long wires and electrical interference, isolated **impulse noise**.
The analog fix is an RC low-pass followed by a Schmitt trigger (a
74HC14). That decomposes the problem into two orthogonal parts, which every
digital debouncer also contains:

1. **Smoothing**: estimate the underlying level from several samples.
2. **Hysteresis (memory)**: separate the switch-on and switch-off thresholds
   so that an estimate hovering near a single threshold cannot chatter. A
   Schmitt trigger is a bistable system with two wells; the output records
   which well the state is in.

The four implementors of `Debounce` below are four ways of combining the
two parts:

| Debouncer | Smoothing | Hysteresis | Filter class |
|---|---|---|---|
| counter (course) | run length ≥ N | accept only after N agreeing samples | nonlinear run-length filter |
| saturating integrator | up/down count | flips only at rails 0 and max | random walk with absorbing rails |
| shift register | window of 8 | all-ones / all-zeros | morphological erosion/dilation |
| EMA + Schmitt | linear first-order IIR | thresholds at 1/4 and 3/4 | linear LPF + comparator |

The EMA `y += α(x − y)` has `H(z) = α / (1 − (1 − α) z⁻¹)`. Setting
`|H(e^{jω})|² = ½` gives the exact corner

  cos ω_c = 1 − α² / (2(1 − α)),

which for small α tends to ω_c ≈ α, so f_c ≈ α·f_s/(2π). With α = 1/8 the
step response first exceeds the 3/4 threshold after
⌈ln(1/4)/ln(7/8)⌉ = 11 samples: the minimum latency, before any bounce
delays it further. A single impulse moves `y` by at most α·full-scale = 1/8,
less than the threshold gap, so isolated glitches can never toggle the
output. Each of the four designs has such an impulse-rejection guarantee:
the counter and integrator reject any pulse shorter than N (respectively
max) samples, and the shift register rejects any pulse shorter than 8.

For Gaussian noise of standard deviation σ around a single threshold, Rice's
formula gives a threshold-crossing rate proportional to e^{−u²/(2σ²)},
where u is the distance to the threshold. Hysteresis replaces "distance to
the threshold" with the full band, and the chatter rate falls exponentially
in the band width.

The traffic light of the same chapter is the other kind of FSM: autonomous
and periodic. Expanded to tick granularity it has 4 + 3 + 1 = 8 states
forming a single cycle (the course output shows `R R R R G G G Y` repeating).
Its transition matrix is a cyclic permutation, whose eigenvalues are the 8th
roots of unity, so the light's output sequence has spectral lines only at
multiples of f_tick/8.

### Worked example

The test signal has 40 transitions with 8-sample bursts (probability of the
new level ramping from 1/9 to 8/9) and 2 % impulse noise in 150-sample
steady phases. `evaluate<D: Debounce>` is generic, so `size_of::<D>()`
reports each design's state.

```rust
fn update(&mut self, raw: bool) -> bool {           // EmaSchmitt
    let x = if raw { 65_535 } else { 0 };
    self.y += (x - self.y) >> self.k;                // EMA, alpha = 2^-k
    if self.y > 3 * 65_536 / 4 { self.out = true }   // upper threshold
    else if self.y < 65_536 / 4 { self.out = false } // lower threshold
    self.out
}
```

```text
6470 samples, 40 true edges, 356 raw transitions
  debouncer            edges  mean lat  max lat  state
  counter (N=5)           40      9.55       14    4 B
  integrator (0..5)       40      9.20       13    3 B
  shift register (8)      40     12.70       17    2 B
  EMA 1/8 + Schmitt       40     14.35       22   12 B
EMA alpha=1/8: w_c = 0.13373 rad/sample = 21.28 Hz at fs = 1 kHz; measured |H| there = 0.7071
```

All four recover exactly the 40 true edges from 356 raw transitions. The
latency ordering follows the effective window length. The EMA's corner
frequency was measured with the generic `measure_gain` lock-in routine on
the `Filter` trait: it drives a sine, correlates against sin and cos, and
returns |H|.

### Exercises

1. Sampling at 1 kHz, bounces last ≤ 5 ms and glitches ≤ 1 ms. Choose N for
   the counter debouncer and state its worst-case latency.
2. Prove that the integrator debouncer with rails 0..=M never toggles on a
   pulse shorter than M samples.
3. Choose k (α = 2⁻ᵏ) for an EMA corner near 5 Hz at f_s = 1 kHz.

<details><summary>Answers</summary>

1. N = 2 rejects 1-sample glitches; worst-case latency ≈ bounce duration +
   N = 7 ms. N = 3 adds margin for 2-sample glitches at 8 ms.
2. Starting at rail 0, each sample changes the count by at most 1, so
   reaching M takes at least M consecutive net-positive steps.
3. α ≈ 2π·5/1000 ≈ 0.031, so k = 5 (α = 1/32).

</details>

### Test sketch

```text
for each D in [Counter, Integrator, ShiftReg, EmaSchmitt]:
    test edges_exact:        evaluate(D, bouncy_button(seed)).edges == 40
    test glitch_immunity:    steady level + isolated 1-sample glitches → no edge
    test latency_bound:      max latency ≤ burst length + window
test ema_corner:             |measure_gain(Ema{1/8}, f_c)| ≈ 1/√2 ± 2e-3
```

---

## Chapter 11 — UART timing, CRCs over GF(2), SPI modes

### Theory

**UART timing tolerance.** An 8N1 frame is 10 bit times (efficiency 80 %;
115 200 baud carries 11 520 B/s). The receiver free-runs its own clock. It
detects the start bit's falling edge on a 16× oversampled grid, which
introduces a delay δ ∈ [0, 1/16) bit, then samples bit i at its nominal
centre, `δ + 0.5 + i` receiver bits after the edge. With the transmitter's
bit time t_b = 1 + e, bit i occupies [i·t_b, (i + 1)·t_b), so:

- TX slow (e > 0): sample i must not fall before bit i begins, so
  `0.5 + δ ≥ i·e`. The worst case is δ = 0 at the stop bit (i = 9):
  e ≤ 0.5/9 = 5.56 %.
- TX fast (e < 0): sample i must fall before bit i ends, so
  `δ + 0.5 + i < (i + 1)(1 − |e|)`, that is `(i + 1)|e| < 0.5 − δ`. The
  worst case is δ → 1/16 at i = 9: |e| < (0.5 − 1/16)/10 = 4.38 %.

The asymmetry comes from the detection delay, which always pushes samples
later. The budget is shared by both ends, which is why ±2 % per side is the
usual rule, and why an uncalibrated ±3 % RC oscillator is risky. Majority
voting over three samples per bit improves noise immunity but narrows the
window.

**Framing and resynchronization.** The course protocol is length-prefixed
without byte stuffing, so a `0x7E` inside a payload is harmless while the
parser is in sync. A lost byte, however, desynchronizes it. With no notion
of time, a **truncated** frame keeps consuming bytes into the *next* frame
until a checksum mismatch, so two frames are lost. Production links add an
inter-byte timeout (Modbus RTU uses 3.5 character times) or make the
delimiter unambiguous by byte stuffing (HDLC, SLIP) or COBS (at most one
byte of overhead per 254). The experiment below shows both behaviors.

**CRC as polynomial division.** Read the k-bit message as M(x) ∈ GF(2)[x].
The r-bit CRC is R(x) = M(x)·xʳ mod G(x), and the transmitted codeword
C(x) = M(x)xʳ + R(x) is divisible by G. An error pattern E(x) goes
undetected iff G | E, because the code is linear. From that one fact:

- if (x + 1) | G, every odd-weight error is detected (E(1) = 1 ≠ 0);
- if G has a nonzero constant term, a burst of length ℓ ≤ r,
  E = xⁱ·B(x) with deg B = ℓ − 1 < r and B(0) = 1, is never divisible by G:
  **all bursts ≤ r are detected**;
- a burst of length r + 1 escapes only when B = G: a fraction 2^−(r−1) of
  such bursts. Longer bursts escape at 2^−r;
- two-bit errors xⁱ + xʲ escape iff x^(j−i) ≡ 1 mod G, so the *order* of x
  modulo G bounds the protected span. A primitive G of degree r has order
  2ʳ − 1;
- for *uniformly random* errors, any r-bit check escapes at ≈ 2^−r. CRC
  strength lies entirely in **structured** errors, which are what real
  channels produce.

A satisfying corollary: **XOR-8 is itself a CRC**, with G(x) = x⁸ + 1. XOR
of bytes is M(x) mod (x⁸ − 1), since x⁸ ≡ 1. Its G has a constant term, so
it catches all bursts ≤ 8 and lets bursts of 9 through at 1/128, exactly
like CRC-8. But x has order 8 modulo x⁸ + 1, so any two flips exactly 8 bits
apart cancel: 8 columns × C(8,2) = 224 undetected double-bit errors in 8
bytes. The table below shows all of this to the digit.

CRC with `init = 0, xorout = 0` is a **linear map** GF(2)ᵏ → GF(2)ʳ;
nonzero init/xorout make it **affine**,
crc(a ⊕ b) = crc(a) ⊕ crc(b) ⊕ crc(0). A table-driven CRC precomputes the
linear map on a byte basis (256 entries); slicing-by-8 extends the idea.
In state-space form the CRC register is a linear dynamical system over
GF(2), s[n+1] = A·s[n] ⊕ b·u[n], with A the companion matrix of G. The CRC
is the final state of an LFSR driven by the message, and the order of A
(its period) is the order of x mod G.

**SPI modes.** CPOL is the idle clock level and CPHA selects the edge: CPHA
= 0 samples on the leading edge and shifts on the trailing edge, CPHA = 1
the reverse. The sampling edge is **rising iff CPOL = CPHA**. Modes {0, 3}
therefore both sample on rising edges and {1, 2} on falling edges, which is
why many devices advertise "mode 0 or 3". A mismatched pair samples on the
edge where the master *changes* MOSI: a setup/hold violation whose outcome
depends on propagation delays, typically data shifted by one bit. At high
SCLK the binding constraint is the MISO round trip:
t_clk/2 ≥ t_pd,out + t_clk→q,device + t_pd,back + t_setup.

### Worked example

```rust
trait Checksum { fn name(&self) -> &'static str; fn width(&self) -> u32; fn compute(&self, data: &[u8]) -> u32; }
// implementors: Xor8, Sum8, CrcMsb{width, poly, init, xorout} (×3 configurations), Crc32 (reflected)

fn gf2_mod(mut dividend: u128, divisor: u128) -> u128 {
    let dlen = 128 - divisor.leading_zeros();
    loop {
        let len = 128 - dividend.leading_zeros();
        if len < dlen { return dividend; }
        dividend ^= divisor << (len - dlen);       // subtract = XOR in GF(2)
    }
}
```

```text
check values of "123456789": XOR-8=0x31 SUM-8=0xdd CRC-8/SMBUS=0xf4 CRC-16/CCITT-FALSE=0x29b1 CRC-16/XMODEM=0x31c3 CRC-32=0xcbf43926
GF(2) long division: (M(x) * x^8) mod 0x107 = 0xf4
table-driven == bitwise: true; CRC-8 linear: true; CRC-16 (init FFFF) affine: true
  undetected errors in 8 data bytes:
  check                 1-bit    2-bit  burst<=8    burst=9  burst 10-12  random 2e5
  XOR-8                     0      224         0    0.00781      0.00391     0.00373
  SUM-8                     0      121         0    0.00781      0.00391     0.00382
  CRC-8/SMBUS               0        0         0    0.00781      0.00391     0.00378
  CRC-16/CCITT-FALSE        0        0         0    0.00000      0.00000     0.00003
  CRC-16/XMODEM             0        0         0    0.00000      0.00000     0.00003
  CRC-32                    0        0         0    0.00000      0.00000     0.00000
truncated frame then a good frame: frames recovered without timeout = 0, with timeout = 1
UART 8N1, 16x oversampling, back-to-back frames: tolerates TX bit 5.5 % long and 4.3 % short (bounds 0.5/9 = 5.56 %, (0.5-1/16)/10 = 4.38 %)
SPI master (rows) vs device (cols), sending 0xb2:
  mode 0: 0xb2  race  race  0xb2
  mode 1: race  0xb2  0xb2  race
  mode 2: race  0xb2  0xb2  race
  mode 3: 0xb2  race  race  0xb2
```

The check values match the standard CRC catalogue. The burst columns hit
2⁻⁷ = 0.00781 and 2⁻⁸ = 0.00391 exactly, since bursts are enumerated
exhaustively. The random column is a 2·10⁵-trial estimate of the same 2⁻⁸
for every 8-bit check. SUM-8 is not a GF(2) code (carries propagate), so its
121 missed double errors depend on the data. The UART sweep (0.1 % steps,
all 256 byte values at 16 start phases) lands just inside both analytic
bounds.

### Exercises

1. Show that XOR-8 equals the CRC with G(x) = x⁸ + 1, init 0.
2. Compute the CRC-8/SMBUS of the single byte `0x01` by hand.
3. Two STM32s with ±2 % internal oscillators talk at 1 Mbaud 8N1. Is the
   link safe?
4. A device datasheet says "SPI mode 0". Will a master in mode 3 work?

<details><summary>Answers</summary>

1. Byte j contributes b_j(x)·x^(8(n−1−j)) and x⁸ ≡ 1 mod (x⁸ + 1), so the
   remainder is Σ b_j(x) = XOR of the bytes (the extra x⁸ factor in the CRC
   definition is also ≡ 1).
2. x⁸ mod (x⁸ + x² + x + 1) = x² + x + 1 = `0x07`, which is also the second
   entry of the lookup table.
3. The worst-case relative error is 4 %: inside the 5.56 % slow-side bound,
   but within 0.4 % of the 4.38 % fast-side bound once real edge-detection
   and noise margins are added. Calibrate the oscillators (trim registers or
   an LSE-based auto-trim) or use a crystal.
4. Usually yes: both sample on the rising edge. The idle clock level differs,
   which matters only if the device checks SCLK at chip-select assertion.

</details>

### Test sketch

```text
for each Checksum c with a catalogue entry: assert c.compute(b"123456789") == catalogue[c]
test crc_is_poly_remainder:    assert gf2_mod(M << r, G) == crc(M)
test linearity:                assert crc8(a^b) == crc8(a)^crc8(b)  (random, equal lengths)
test burst_detection:          for all bursts ℓ ≤ r: crc detects
test uart_tolerance:           uart_ok(1.0 ± 0.04) && !uart_ok(1.0 + 0.06)
test spi_matrix:               ok(m, d) == (sampling_edge(m) == sampling_edge(d))
test framer_timeout:           truncated + good → 0 frames; with timeout() between → 1 frame
```

---

## Chapter 12 — Fixed point: quantization, biquads, CORDIC

### Theory

**Q formats.** Qm.n stores x·2ⁿ in an integer: resolution Δ = 2⁻ⁿ and range
[−2ᵐ, 2ᵐ − Δ] (ARM convention: m excludes the sign bit). The course's Q16.16
in an `i32` is really Q15.16: range ±32768, Δ ≈ 1.53·10⁻⁵. Addition is exact
in the same format. A product Qa.b × Qc.d is Q(a+c).(b+d) in double width,
so the shift back down is where **rounding** happens. An arithmetic right
shift is floor, biased by −Δ/2. Adding 2^(s−1) first gives round-half-up,
which is unbiased on average. Note the corner case Q1.15 × Q1.15 → Q1.31:
(−1)·(−1) = +1 overflows, which is why Q31 multiply routines saturate (on
a Cortex-M4 with `SSAT`/`QADD`; `SMMULR` gives the rounded high word).

**The quantization noise model** (Bennett, 1948; Widrow): for a "busy"
signal the rounding error is uniform on [−Δ/2, Δ/2), so its variance is
Δ²/12 and it is white. For a full-scale sine of b bits, P_s = (2^(b−1)Δ)²/2
and P_n = Δ²/12, which gives

  SQNR = 6.02·b + 1.76 dB.

The model breaks for low-level or periodic signals: the error then
correlates with the signal and appears as harmonics (spurs) instead of a
noise floor. Subtractive or TPDF dither restores it at a small noise cost.

**Biquads and the poles-near-1 problem.** A second-order section is

  H(z) = (b₀ + b₁z⁻¹ + b₂z⁻²) / (1 + a₁z⁻¹ + a₂z⁻²),

with complex poles at radius r = √a₂ and angle θ, where cos θ = −a₁/(2r).
For a low cutoff f₀ ≪ f_s the poles crowd toward z = 1. Two separate effects
then degrade a fixed-point implementation:

1. **Coefficient quantization.** The DC gain is Σb / (1 + a₁ + a₂). Both the
   numerator and the denominator are tiny differences of O(1) numbers. At
   100 Hz / 48 kHz, b₀ ≈ 4.2·10⁻⁵ is 0.70 LSB in Q14 and rounds to 1. The
   denominator, which is about 2.8 LSB exactly, rounds to 2. The result is a
   DC gain of 3/2 instead of 1.
2. **State (round-off) quantization.** In Direct Form I the output is
   rounded once per sample and fed back. That rounding noise is shaped by
   1/A(z), whose noise power gain Σh²[n] grows like 1/(1 − r) as the poles
   approach the unit circle. Physically, a lightly damped resonator
   integrates the noise injected into it: its stationary variance scales
   inversely with the damping, a fluctuation–dissipation relation in
   miniature.

Remedies, in order of cost: wider coefficients (Q30); wider state (q31
state with a 64-bit accumulator, as in CMSIS-DSP's `arm_biquad_cas_df1_32x64_q31`);
error feedback (noise shaping of the round-off); structures with lower
sensitivity near z = 1 (coupled form, lattice, δ-operator); or decimating
first so that f₀/f_s grows. The example isolates (1) and (2) and fixes each
in turn.

**CORDIC** (Volder, 1959) rotates (x, y) by ±atan 2⁻ⁱ using only shifts and
adds:

  x' = x ∓ y·2⁻ⁱ,  y' = y ± x·2⁻ⁱ,  z' = z ∓ atan 2⁻ⁱ,

steering by the sign of the residual angle z. Each micro-rotation scales the
vector by √(1 + 2⁻²ⁱ), so starting from x = K = Π 1/√(1 + 2⁻²ⁱ) ≈ 0.607253
yields (cos θ, sin θ) directly. The reachable angle range is
Σ atan 2⁻ⁱ ≈ 1.743 rad, which covers ±π/2. After n steps the residual angle
is bounded by the last micro-rotation, atan 2^−(n−1) ≈ 2^−(n−1), so the
method gains **one bit per iteration**. The measured errors sit within
about 1 % of 2⁻⁷, 2⁻¹¹, 2⁻¹⁵, …, until the n truncated shifts (each losing < 2⁻³⁰)
set a floor near n·2⁻³⁰. Vectoring mode (drive y → 0) yields atan2 and the
magnitude, used in PLL phase detectors and FM demodulators; hyperbolic mode
yields exp and ln. On a Cortex-M4 with a single-cycle multiplier, a minimax
polynomial usually beats CORDIC. CORDIC wins where multipliers are absent or
expensive (FPGAs, M0-class parts, ASICs).

### Worked example

```rust
/// Direct Form I: Q1.15 input, coefficients with `frac` bits, state with
/// `state` bits, one wide accumulator, one rounding per output, saturation.
impl Filter for BiquadQ {
    fn step(&mut self, x: f64) -> f64 {
        let xs = q15(x) << (self.state - 15);
        let acc = mac(b0, xs) + mac(b1, x1) + mac(b2, x2) - mac(a1, y1) - mac(a2, y2);
        let y = round_shift(acc, self.frac).clamp(-full, full - 1);
        /* shift delay lines */ y as f64 / full as f64
    }
}
```

```text
Q.8: round mean -0.0008 Δ, var 1.0023 Δ²/12; floor mean -0.5001 Δ
Q.15: round mean -0.0009 Δ, var 1.0009 Δ²/12; floor mean -0.4996 Δ
  bits | SQNR measured | 6.02b + 1.76
     8 |      50.01 dB |    49.92 dB
    12 |      74.17 dB |    74.00 dB
    16 |      98.11 dB |    98.08 dB
  f0       coeffs state  DC gain   pole radius  output SNR vs f64
   1000 Hz  Q14    Q15    1.0000   0.911589       47.1 dB
   1000 Hz  Q30    Q15    1.0000   0.911595       48.1 dB
    100 Hz  Q14    Q15    1.5000   0.990772        5.1 dB
    100 Hz  Q30    Q15    1.0000   0.990787        8.8 dB
    100 Hz  Q30    Q31    1.0000   0.990787      102.0 dB
  exact pole radius at 100 Hz: 0.990787
  Q30 biquad measured |H(f0)| = 0.7071 (Butterworth: 0.7071)
  CORDIC iters | max |sin err| | max |cos err|
             8 |      7.748e-3 |      7.748e-3
            12 |      4.833e-4 |      4.833e-4
            16 |      3.049e-5 |      3.049e-5
            20 |      1.903e-6 |      1.903e-6
            24 |      1.214e-7 |      1.214e-7
            30 |      1.054e-8 |      1.319e-8
```

Read the biquad table top-down. At 1 kHz the coefficients barely matter and
the q15 state limits the SNR to about 48 dB. At 100 Hz, Q14 coefficients
wreck the DC gain; Q30 coefficients fix the gain but leave the SNR at 8.8 dB
because the q15 state noise is amplified by the high-Q poles. Only q31 state
gives 102 dB. The reference filter receives the same Q1.15 input, so these
SNRs measure the filter's arithmetic alone. The fixed-point biquad is a
`Filter` too, so `measure_gain` confirms the Butterworth −3 dB point.

### Exercises

1. Explain the 100 Hz / Q14 DC gain of exactly 1.5000.
2. A 12-bit ADC measures SINAD = 68 dB. What is its ENOB?
3. Why does CORDIC's error halve per iteration, and why does the 30-iteration
   row miss 2⁻²⁹?
4. Implement the course's Q16.16 `mul` with round-to-nearest. What bias does
   the current `>>` introduce in a 1000-term dot product?

<details><summary>Answers</summary>

1. b₀, b₁, b₂ ≈ 0.70, 1.39, 0.70 LSB each round to 1, so Σb = 3 LSB; the
   denominator 1 + a₁ + a₂ rounds to 2 LSB; 3/2 = 1.5.
2. ENOB = (68 − 1.76)/6.02 = 11.0 bits.
3. The residual angle after step n is at most the step size
   atan 2^−(n−1). At n = 30, 2⁻²⁹ ≈ 1.9·10⁻⁹ lies below the truncation floor
   of up to 30 shifts × 2⁻³⁰ ≈ 2.8·10⁻⁸.
4. `((a as i64 * b as i64 + (1 << 15)) >> 16) as i32`. Floor contributes
   −Δ/2 per term, so a 1000-term sum drifts by about −500 Δ ≈ −7.6·10⁻³ in
   expectation.

</details>

### Test sketch

```text
test rounding_noise:      var(round error) / (Δ²/12) ∈ [0.97, 1.03]; mean(floor error) ≈ −Δ/2
test sqnr_law:            |SQNR(b) − (6.02b + 1.76)| < 0.5 dB for b in {8,12,16}
test biquad_dc_gain:      Q30 coefficients: |dc_gain − 1| < 1e-4
test biquad_state_width:  SNR(q31 state) − SNR(q15 state) > 60 dB at f0 = 100 Hz
test cordic_bits:         err(16) < err(8)/100; err(30) < 30·2^-30
```

---

## Chapter 13 — Sensor drivers: sign, buses, pull-ups

### Theory

**The sensor speaks fixed point.** The TMP102's 12-bit result is a
two's-complement Q8.4 number in °C (Δ = 2⁻⁴ = 0.0625 °C), left-justified in
a 16-bit word. The sign-correct decode is: reassemble the word as `i16`, then
shift right arithmetically by 4. The arithmetic shift replicates the sign
bit, which *is* sign extension. The original `src/main.rs` reassembled the
value as `u16`; every negative temperature then read as +201 to +256 °C
(−0.0625 °C became 255.937 °C). Positive readings were unaffected, so the
course demo never showed the bug. It is now fixed with the one-line `i16`
decode, and the output is unchanged.

`raw × 625 / 10` truncates toward zero, so −0.0625 °C prints as −62 m°C, not
−62.5. That is harmless for display, but the error is signed and therefore
not symmetric around zero. Better options are to keep the value in native
1/16 °C units, or to round explicitly.

**Resolution is not accuracy.** The LSB is 0.0625 °C while the part's
accuracy is about ±0.5 °C, an eightfold gap. Averaging N readings shrinks
white noise by √N; it does nothing for offset, which needs calibration.

**I²C physics.** SDA and SCL are open-drain, wired-AND lines pulled up by a
resistor R into the bus capacitance C_b. The rising edge is an RC charge.
The specification measures rise time between 30 % and 70 % of V_DD:

  V(t) = V_DD(1 − e^{−t/RC})  ⇒  t_r = t(0.7) − t(0.3) = RC·ln(0.7/0.3) = 0.8473·RC,

so R_max = t_r,max / (0.8473·C_b). The lower bound comes from the sink
current: R_min = (V_DD − V_OL)/I_OL, which at 3.3 V, 0.4 V and 3 mA is
967 Ω. Wired-AND also gives **arbitration**: a master that sends 1 but reads
0 has lost the bus to another master, and must retry. A **NACK** means no
device answered, and must not be retried blindly. The fault-injecting
decorator below models the first and the wrong address models the second,
and the retry policy treats them differently.

**Three implementors, three kinds of test.** A *behavioral model*
(`Tmp102Model`) checks the conversion over the datasheet's table. A *scripted
mock* (`MockBus`, in the style of `embedded-hal-mock`) pins the exact bus
traffic. A *fault-injecting decorator* (`FlakyBus<B>`, which wraps any bus)
checks the error handling. The driver is the same generic code in all three
cases.

### Worked example

```rust
fn read_millicelsius(&mut self) -> Result<i32, BusError> {
    let mut rx = [0u8; 2];
    self.bus.write_read(self.addr, &[0x00], &mut rx)?;
    let raw = i16::from_be_bytes(rx) >> 4;     // arithmetic shift = sign extension
    Ok(raw as i32 * 625 / 10)
}
```

```text
  raw 0x7ff ->   127937 m°C (unsigned decode would say  127937)
  raw 0x190 ->    25000 m°C (unsigned decode would say   25000)
  raw 0x004 ->      250 m°C (unsigned decode would say     250)
  raw 0x000 ->        0 m°C (unsigned decode would say       0)
  raw 0xfff ->      -62 m°C (unsigned decode would say  255937)
  raw 0xe70 ->   -25000 m°C (unsigned decode would say  231000)
  raw 0xc90 ->   -55000 m°C (unsigned decode would say  201000)
mock bus: Ok(-25000), Ok(25000); script consumed 2/2, mismatches 0
flaky bus (fails every 3rd): attempts per read [1, 1, 2, 1], value Ok(21000)
wrong address: Err(Nack) after 1 attempt(s) — NACK is not retried
I2C standard 100 kHz: t_r <= 1000 ns, Cb = 200 pF -> R_pullup <= 5901 Ω
I2C fast 400 kHz: t_r <= 300 ns, Cb = 200 pF -> R_pullup <= 1770 Ω
```

### Exercises

1. Decode `[0xE7, 0x00]` by hand.
2. Write a decode that rounds to the nearest m°C for both signs.
3. Six sensors on one fast-mode bus add up to 250 pF. Is there a pull-up
   value that satisfies both bounds at 3.3 V?
4. Write a mock-based test proving the driver never writes the
   configuration register (pointer `0x01`) during a temperature read.

<details><summary>Answers</summary>

1. `0xE700` as i16 is −6400; `>> 4` gives −400; × 62.5 m°C = −25 000 m°C.
2. `(raw * 625 + if raw < 0 { -5 } else { 5 }) / 10`.
3. R_max = 300 ns / (0.8473 × 250 pF) ≈ 1.42 kΩ ≥ R_min ≈ 0.97 kΩ, so yes,
   with little margin. Beyond that, use a bus buffer or a current-source
   pull-up.
4. Script only `(0x48, [0x00], …)` transactions; any other `tx` increments
   `mismatches`; assert `mismatches == 0` and the script is fully consumed.

</details>

### Test sketch

```text
test datasheet_table:    for (raw, mC) in TMP102 table: model(raw) → driver → assert == mC
test exact_bus_traffic:  MockBus script [(0x48,[0x00],[0xE7,0x00])]; assert −25000; assert consumed
test retry_policy:       FlakyBus(period=3): assert attempts == [1,1,2,1]
test nack_not_retried:   wrong address → Err(Nack) after 1 attempt
```

---

## Chapter 14 — Scheduling analysis and tick arithmetic

### Theory

**Cyclic executives.** The course's tasks (periods 2, 5 and 6 ticks) repeat
with the hyperperiod lcm(2, 5, 6) = 30. A table-driven executive can be
verified exhaustively over one hyperperiod, which is how safety-critical
systems are still built.

**Tick arithmetic.** A `u32` millisecond tick wraps after 2³² ms = 49.7
days. `now >= next` is wrong across the wrap: `next` wraps first and the
comparison becomes true early, producing a burst of firings followed by a
gap. The wrap-safe test interprets the difference as signed,
`(now.wrapping_sub(next) as i32) >= 0`, which is valid while the two times
are within 2³¹ ticks (24.9 days at 1 kHz) of each other. Linux's
`time_after()` is the same idea. A real-world consequence of an unguarded
counter: an airworthiness directive on one airliner's generator control
units required a power cycle before a 32-bit centisecond counter overflowed
at 248 days.

**Drift.** `next += period` keeps the long-run rate *exactly* 1/period,
whatever the jitter: lateness is absorbed and never accumulated. A clock
disciplined this way is phase-locked to the tick. `next = now + period`
adds each lateness to the phase, which then performs a random walk
(phase diffusion) and falls further behind. The drift-free rule has one
caveat: a task that is late by more than one period runs in a catch-up
burst. Production schedulers decide explicitly whether to catch up or skip
(`next += period·k`).

**Rate-monotonic analysis.** For preemptive fixed priorities with
priority ordered by period, Liu & Layland (1973) proved that n tasks are
schedulable if U = Σ Cᵢ/Tᵢ ≤ n(2^{1/n} − 1), a bound that falls to ln 2 as
n grows. That bound is **sufficient, not necessary**. The exact test is
**response-time analysis** (Joseph & Pandya, 1986): with all tasks released
together (the *critical instant*, proved to be the worst case), the
response time of task i is the least fixed point of

  Rᵢ = Cᵢ + Σ_{j<i} ⌈Rᵢ / Tⱼ⌉·Cⱼ.

The right-hand side is a monotone staircase in R, so iterating from Cᵢ
converges, or exceeds Tᵢ and proves the task unschedulable. Blocking from
lower-priority critical sections adds a term Bᵢ; under SRP (Chapter 9) it is
at most one section. EDF is optimal on one core and reaches U ≤ 1, at the
cost of dynamic priorities.

### Worked example

```rust
fn response_times(tasks: &[(u32, u32)]) -> Vec<Option<u32>> {
    tasks.iter().enumerate().map(|(i, &(ci, ti))| {
        let mut r = ci;
        loop {
            let next = ci + tasks[..i].iter().map(|&(cj, tj)| r.div_ceil(tj) * cj).sum::<u32>();
            if next > ti { return None; }
            if next == r { return Some(r); }
            r = next;
        }
    }).collect()
}
```

```text
course task periods [2, 5, 6]: hyperperiod = 30 ticks
Liu-Layland bound n(2^(1/n)-1): n=1: 1.0000, n=2: 0.8284, n=3: 0.7798, n=4: 0.7568; limit ln 2 = 0.6931
tasks (C,T) [(1, 4), (2, 6), (3, 12)]: U = 0.8333 > 0.7798, RTA = [Some(1), Some(3), Some(10)], simulated worst = [1, 3, 10]
tasks [(1, 4), (2, 6), (5, 12)] (U = 1.0): RTA = [Some(1), Some(3), Some(12)]
tasks [(1, 4), (2, 6), (6, 12)] (U > 1): RTA = [Some(1), Some(3), None]
ticks since u32::MAX-9 at which a period-4 task fired: naive `now >= next` [0, 4, 8, 9, 16], wrap-safe [0, 4, 8, 12, 16]
100000 ticks, period 10, jittery loop: `next += period` ran 10000x, `next = now + period` ran 9557x
```

The first task set violates the Liu–Layland bound yet RTA proves it
schedulable, and a unit-step preemptive simulation from the critical instant
reproduces the response times exactly. Even U = 1.0 is schedulable here,
with zero slack. In the wrap experiment the naive comparison fires the same
*number* of times, but at the wrong ticks (8, 9, then a 7-tick gap), which
is why the test asserts the schedule rather than a count.

### Exercises

1. Iterate RTA by hand for task 3 of the first set.
2. Add a blocking term B₁ = 1 to the highest-priority task of the first
   set. Is it still schedulable?
3. Your firmware uses `u32` ms ticks and wrap-safe comparison. What is the
   longest delay a task may request?

<details><summary>Answers</summary>

1. R = 3 → 3 + 1 + 2 = 6 → 3 + 2 + 2 = 7 → 3 + 2 + 4 = 9 → 3 + 3 + 4 = 10
   → 3 + 3 + 4 = 10. The fixed point 10 ≤ 12.
2. R₁ = 2 ≤ 4. The others are unchanged unless they are also blocked (then
   add Bᵢ to their equations), so yes.
3. Less than 2³¹ ms ≈ 24.9 days. Longer delays need a wider counter or an
   epoch counter.

</details>

### Test sketch

```text
test rta_matches_sim:     for task sets: assert rta == simulate_critical_instant
test rta_detects_overload: assert rta([(1,4),(2,6),(6,12)])[2] == None
test wrap_safe_schedule:  start at u32::MAX-9; assert fire ticks == [0,4,8,12,16]
test no_drift:            jittery loop over 1e5 ticks: runs == 1e5 / period
```

---

## Chapter 15 — The capstone as a control loop

### Theory

The greenhouse is a first-order thermal system, C·dT/dt =
−(T − T_amb)/R_th + P·u, that is, a time constant τ = R_th·C and a heating
rate G = P/C. Over a sample interval with the input held constant
(zero-order hold) it discretizes *exactly*:

  T[k+1] = T_∞ + (T[k] − T_∞)·e^{−Δt/τ},  with T_∞ = T_amb + G·τ·u.

The steady-state heater duty that holds the setpoint is
u* = (T_set − T_amb)/(Gτ). With the example's numbers (τ = 600 s,
G = 0.02 °C/s, T_amb = 12 °C, T_set = 21 °C) that is 9/12 = 0.75.

**Bang-bang control** (the course's capstone) is relay feedback. With no
delay it would chatter at the sample rate. With dead time d (sensor lag plus
the sample-and-hold) it settles into a **limit cycle** whose amplitude is
about the heating or cooling rate times d. Describing-function analysis
predicts it: an ideal relay of output ±M has gain N(A) = 4M/(πA), and
oscillation occurs where the plant's Nyquist curve meets −1/N(A).
Åström–Hägglund relay autotuning turns this into a measurement: the
limit-cycle period and amplitude give the ultimate period and gain from
which a PID is tuned. In the course capstone the 0.75 °C-per-tick heating
step makes the cycle visible (21.000 → 20.750 → 21.500 …).

**Hysteresis** trades ripple for relay life. Without dead time, the
temperature climbs the band 2h at r_up and falls at r_down, so the period is
2h/r_up + 2h/r_down. Dead time d adds an overshoot of r·d at each reversal
and widens the effective band, so the measured period is longer than this
bound.

**PI control** with a proportional actuator (a solid-state relay with fast
PWM or phase control) removes steady-state error through its integral
action. Anti-windup (conditional integration, as below) stops the
integrator from charging while the actuator is saturated during warm-up.
One revealing artifact: the sensor floors to 0.0625 °C, so the error is
exactly zero anywhere in [21, 21.0625). In this noise-free model the
integrator stops inside that quantization cell and the temperature parks a
hair above 21.000. A real sensor's noise dithers the loop, and the RMS
error becomes noise-limited. In fixed point the same loop meets Chapter 12's
small-increment problem: Ki·e is far below one LSB of a Q16.16 output, so
the integrator needs a wider accumulator.

### Worked example

```rust
trait Controller {
    fn name(&self) -> &'static str;
    fn update(&mut self, setpoint: f64, measured: f64) -> f64;   // heater command in [0, 1]
    fn continuous(&self) -> bool { false }                       // default method
}
// implementors: BangBang, Hysteresis { h: 0.25 }, Pi { kp: 0.5, ki: 0.002 }
```

The plant runs for 4 h at 1 s steps; the sensor quantizes to 0.0625 °C and
lags 2 s. The statistics cover the last 2 h.

```text
plant: tau 600 s, heater +0.02 °C/s, ambient 12 °C, setpoint 21 °C; last 2 h of 4 h:
  controller             RMS err   peak-peak  relay edges
  bang-bang           1.19e-2 °C  3.49e-2 °C         1804
  hysteresis ±0.25    1.73e-1 °C  5.91e-1 °C           91
  PI (continuous)     1.13e-8 °C  5.51e-8 °C          n/a
hysteresis: r_up = 0.0050 °C/s, r_down = 0.0150 °C/s; predicted period >= 133 s, measured 158 s
```

Bang-bang has a small error but switches the relay 1804 times in 2 h, one
edge every 4 s: a mechanical relay would wear out within weeks.
Hysteresis cuts switching about twentyfold for a 0.59 °C ripple, slightly
more than the 0.5 °C band because of the dead time. The measured period
exceeds the dead-time-free bound for the same reason. PI parks in the
quantization cell as explained above.

### Exercises

1. Derive u* and check it against the plant constants.
2. Extend the hysteresis period formula with dead time d.
3. Implement the PI in Q16.16. How many fraction bits does the integrator
   need for Ki·e to be representable at e = 1 LSB of the sensor?
4. What does relay autotuning measure from the bang-bang limit cycle, and
   how would you turn it into PI gains?

<details><summary>Answers</summary>

1. Setting dT/dt = 0: (T_set − T_amb)/τ = G·u*, so u* = 9/(600·0.02) = 0.75.
2. Each reversal overshoots by r·d, so the travel per half-cycle becomes
   2h + (r_up + r_down)·d, and the period is
   (2h + (r_up + r_down)d)·(1/r_up + 1/r_down).
3. Ki·e = 0.002 × 0.0625 = 1.25·10⁻⁴ ≈ 8 LSB of Q16.16 (2⁻¹⁶ ≈ 1.5·10⁻⁵),
   representable but coarse. A slower Ki of 10⁻⁴ (6.25·10⁻⁶ per step) needs at least 18
   fraction bits; use a Q8.24 integrator.
4. The ultimate period P_u and amplitude a give the ultimate gain
   K_u = 4M/(πa). Ziegler–Nichols-style rules then set, for example,
   Kp = 0.45 K_u and Ti = P_u/1.2.

</details>

### Test sketch

```text
for each Controller c (via &mut dyn Controller):
    test bounded_output:     ∀k: 0 ≤ c.update(sp, y) ≤ 1
test hysteresis_fewer_edges: edges(hyst) < edges(bang)/2
test hysteresis_period:      measured_period ≥ 2h/r_up + 2h/r_down
test pi_best_rms:            rms(pi) < min(rms(bang), rms(hyst))
test anti_windup:            after 1 h saturated warm-up, overshoot < 0.5 °C
```

---

## Further reading

- Steve Klabnik and Carol Nichols, *The Rust Programming Language*, 2nd ed., 2023.
- Rust Embedded Working Group, *The Embedded Rust Book* and *The Embedonomicon* (continuously updated).
- Mara Bos, *Rust Atomics and Locks*, 2023.
- Ralf Jung, Jacques-Henri Jourdan, Robbert Krebbers, Derek Dreyer, "RustBelt: Securing the Foundations of the Rust Programming Language", POPL 2018.
- Ralf Jung, Hoang-Hai Dang, Jeehoon Kang, Derek Dreyer, "Stacked Borrows: An Aliasing Model for Rust", POPL 2020.
- Jean-Yves Girard, "Linear Logic", *Theoretical Computer Science*, 1987.
- Philip Wadler, "Linear Types Can Change the World!", 1990; and "Theorems for Free!", FPCA 1989.
- Robert E. Strom and Shaula Yemini, "Typestate: A Programming Language Concept for Enhancing Software Reliability", *IEEE TSE*, 1986.
- Luc Maranget, "Warnings for Pattern Matching", *Journal of Functional Programming*, 2007.
- Hans-J. Boehm and Sarita V. Adve, "Foundations of the C++ Concurrency Memory Model", PLDI 2008.
- Leslie Lamport, "Specifying Concurrent Program Modules", *ACM TOPLAS*, 1983.
- Maurice Herlihy and Nir Shavit, *The Art of Multiprocessor Programming*, 2008.
- Joseph Yiu, *The Definitive Guide to ARM Cortex-M3 and Cortex-M4 Processors*, 3rd ed., 2014.
- T. P. Baker, "Stack-Based Scheduling of Realtime Processes", *Real-Time Systems*, 1991.
- C. L. Liu and James W. Layland, "Scheduling Algorithms for Multiprogramming in a Hard-Real-Time Environment", *JACM*, 1973.
- M. Joseph and P. Pandya, "Finding Response Times in a Real-Time System", *The Computer Journal*, 1986.
- Giorgio Buttazzo, *Hard Real-Time Computing Systems*, 3rd ed., 2011.
- Jack Ganssle, "A Guide to Debouncing", The Ganssle Group, 2008.
- S. O. Rice, "Mathematical Analysis of Random Noise", *Bell System Technical Journal*, 1944–45.
- W. W. Peterson and D. T. Brown, "Cyclic Codes for Error Detection", *Proceedings of the IRE*, 1961.
- Ross N. Williams, "A Painless Guide to CRC Error Detection Algorithms", 1993.
- Philip Koopman and Tridib Chakravarty, "Cyclic Redundancy Code (CRC) Polynomial Selection for Embedded Networks", DSN 2004.
- Stuart Cheshire and Mary Baker, "Consistent Overhead Byte Stuffing", *IEEE/ACM Transactions on Networking*, 1999.
- NXP Semiconductors, *UM10204: I²C-bus Specification and User Manual*, Rev. 7, 2021.
- Texas Instruments, *TMP102 Low-Power Digital Temperature Sensor* datasheet (SBOS397).
- W. R. Bennett, "Spectra of Quantized Signals", *Bell System Technical Journal*, 1948.
- Bernard Widrow and István Kollár, *Quantization Noise*, 2008.
- Leland B. Jackson, "On the Interaction of Roundoff Noise and Dynamic Range in Digital Filters", *Bell System Technical Journal*, 1970.
- Alan V. Oppenheim and Ronald W. Schafer, *Discrete-Time Signal Processing*, 3rd ed., 2010.
- Jack E. Volder, "The CORDIC Trigonometric Computing Technique", *IRE Transactions on Electronic Computers*, 1959.
- J. S. Walther, "A Unified Algorithm for Elementary Functions", Spring Joint Computer Conference, 1971.
- Torbjörn Granlund and Peter L. Montgomery, "Division by Invariant Integers using Multiplication", PLDI 1994.
- Henry S. Warren, Jr., *Hacker's Delight*, 2nd ed., 2012.
- Karl J. Åström and Tore Hägglund, "Automatic Tuning of Simple Regulators with Specifications on Phase and Amplitude Margins", *Automatica*, 1984.
- Karl J. Åström and Richard M. Murray, *Feedback Systems*, 2008.
- Sigurd Skogestad, "Simple Analytic Rules for Model Reduction and PID Controller Tuning", *Journal of Process Control*, 2003.
