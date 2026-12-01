// ============================================================================
//  theory_examples.rs — self-checking worked examples for THEORY.md
// ============================================================================
//
//  Every worked example in THEORY.md lives here, one function per chapter,
//  in the same order as src/main.rs. Each example prints its results AND
//  asserts them through a `Checker`; the program exits with status 1 if any
//  check fails, so `make theory` doubles as a CI test.
//
//  Unlike src/main.rs (which keeps exactly one `unsafe` block for teaching),
//  this file needs `unsafe` in three audited places: the volatile register
//  cell (Chapter 5), the lock-free SPSC queue (Chapter 8), and nowhere else.
//
//  Recurring abstractions (traits with several implementors):
//    Filter      — f64 in, f64 out: EMA, f64 biquad, fixed-point biquad
//    Sensor      — three sensors behind one trait (static vs dyn dispatch)
//    OutputPin   — GPIO, relay, active-low adapter, recording test double
//    Debounce    — counter, integrator, shift-register, EMA + Schmitt
//    Checksum    — XOR, additive sum, three MSB-first CRCs, reflected CRC-32
//    SpiMode     — the four (CPOL, CPHA) modes as zero-sized types
//    I2cBus      — device model, scripted mock, fault-injecting decorator
//    Controller  — bang-bang, hysteresis, PI
//
//  Build & run:  make theory
// ============================================================================

use std::cell::{RefCell, UnsafeCell};
use std::mem::{offset_of, size_of};
use std::num::NonZeroU16;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

// ===========================================================================
// SHARED INFRASTRUCTURE
// ===========================================================================

/// Collects assertion results; failures are printed, and main() exits 1.
struct Checker {
    passed: u32,
    failed: u32,
}

impl Checker {
    fn new() -> Self {
        Checker { passed: 0, failed: 0 }
    }

    fn check(&mut self, what: &str, ok: bool) {
        if ok {
            self.passed += 1;
        } else {
            self.failed += 1;
            println!("  FAIL: {what}");
        }
    }
}

fn chapter(title: &str) {
    println!("\n=== {title} ===");
}

/// xorshift32: a deterministic noise source, so every run prints the same
/// numbers (the same determinism trick as the capstone in src/main.rs).
#[derive(Clone)]
struct Rng(u32);

impl Rng {
    fn next_u32(&mut self) -> u32 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        self.0 = x;
        x
    }

    /// Uniform in [0, 1).
    fn unit(&mut self) -> f64 {
        self.next_u32() as f64 / 4_294_967_296.0
    }

    /// Uniform integer in [0, n) by multiply-high (no modulo bias to speak of).
    fn below(&mut self, n: u32) -> u32 {
        ((self.next_u32() as u64 * n as u64) >> 32) as u32
    }
}

/// A discrete-time single-input single-output system: x[n] -> y[n].
/// Implemented by the EMA (Ch 10), the f64 biquad and the fixed-point
/// biquad (Ch 12); `measure_gain` works on any of them.
trait Filter {
    fn step(&mut self, x: f64) -> f64;
}

/// Lock-in amplifier: drive with sin(2π f n), correlate the steady-state
/// output against sin and cos, return the amplitude ratio |H(e^{jω})|.
fn measure_gain(f: &mut dyn Filter, cycles_per_sample: f64, n: usize) -> f64 {
    let w = 2.0 * std::f64::consts::PI * cycles_per_sample;
    let settle = n / 4;
    let (mut i_acc, mut q_acc) = (0.0, 0.0);
    for k in 0..n {
        let y = f.step((w * k as f64).sin());
        if k >= settle {
            i_acc += y * (w * k as f64).sin();
            q_acc += y * (w * k as f64).cos();
        }
    }
    let m = (n - settle) as f64;
    2.0 * (i_acc * i_acc + q_acc * q_acc).sqrt() / m
}

fn db(power_ratio: f64) -> f64 {
    10.0 * power_ratio.log10()
}

// ===========================================================================
// CHAPTER 1 — INTEGERS ARE THE RING Z/2^n
// ===========================================================================

/// Number of correct low bits of a*x as an inverse (32 = exact).
fn correct_bits(a: u32, x: u32) -> u32 {
    (a.wrapping_mul(x) ^ 1).trailing_zeros()
}

/// Inverse of an odd `a` modulo 2^32 by Newton/Hensel lifting:
/// x <- x(2 - a x). If a x = 1 + 2^m e, then a x' = 1 - 2^{2m} e^2, so the
/// number of correct bits doubles per step. x0 = a is correct to 3 bits
/// because every odd square is 1 mod 8.
fn inverse_mod_2_32(a: u32) -> (u32, Vec<u32>) {
    let mut x = a;
    let mut bits = vec![correct_bits(a, x)];
    while a.wrapping_mul(x) != 1 {
        x = x.wrapping_mul(2u32.wrapping_sub(a.wrapping_mul(x)));
        bits.push(correct_bits(a, x));
    }
    (x, bits)
}

/// x / 10 without a divider: multiply by ceil(2^19 / 10) and shift.
fn div10_u16(x: u16) -> u16 {
    ((x as u32 * 52_429) >> 19) as u16
}

/// x / 10 for all u32: multiply by ceil(2^35 / 10) = 0xCCCC_CCCD, shift 35.
fn div10_u32(x: u32) -> u32 {
    ((x as u64 * 0xCCCC_CCCD) >> 35) as u32
}

fn ch1(c: &mut Checker) {
    chapter("1. Fundamentals: integers are the ring Z/2^n");

    let a: u32 = 0xDEAD_BEEF;
    let (inv, bits) = inverse_mod_2_32(a);
    println!("inverse of {a:#010x} mod 2^32 = {inv:#010x}");
    println!("correct low bits after each Newton step: {bits:?}");
    c.check("a * inv == 1 (mod 2^32)", a.wrapping_mul(inv) == 1);
    c.check(
        "Newton step at least doubles the correct bits",
        bits.windows(2).all(|w| w[1] >= (2 * w[0]).min(32)),
    );

    let ok16 = (0..=u16::MAX).all(|x| div10_u16(x) == x / 10);
    let mut rng = Rng(0x1234_5678);
    let mut ok32 = [0u32, 9, 10, 99, u32::MAX - 1, u32::MAX]
        .iter()
        .all(|&x| div10_u32(x) == x / 10);
    for _ in 0..1_000_000 {
        let x = rng.next_u32();
        ok32 &= div10_u32(x) == x / 10;
    }
    println!("x/10 == (x*52429)>>19 for all 65536 u16: {ok16}");
    println!("x/10 == (x*0xCCCCCCCD)>>35 on 1e6 random u32 + edges: {ok32}");
    c.check("magic division u16 exhaustive", ok16);
    c.check("magic division u32 sampled", ok32);

    let w = 30_000i16.wrapping_add(10_000);
    let s = 30_000i16.saturating_add(10_000);
    let k = 30_000i16.checked_add(10_000);
    println!("i16 30000 + 10000: wrapping {w}, saturating {s}, checked {k:?}");
    c.check("wrapping is arithmetic mod 2^16", w as i32 == 40_000 - 65_536);
    c.check("saturating clips at i16::MAX", s == i16::MAX);
    c.check("checked reports overflow", k.is_none());
}

// ===========================================================================
// CHAPTER 2 — AFFINE OWNERSHIP AS A RESOURCE LOGIC
// ===========================================================================

/// The `take()` singleton every PAC exposes: the hardware exists once, so
/// the token that grants access to it can be obtained once.
struct Peripherals {
    _private: (),
}

static PERIPHERALS_TAKEN: AtomicBool = AtomicBool::new(false);

impl Peripherals {
    fn take() -> Option<Peripherals> {
        if PERIPHERALS_TAKEN.swap(true, Ordering::AcqRel) {
            None
        } else {
            Some(Peripherals { _private: () })
        }
    }
}

/// A guard that logs its own destruction, to observe drop order.
struct Guard<'a> {
    name: &'static str,
    log: &'a RefCell<Vec<&'static str>>,
}

impl Drop for Guard<'_> {
    fn drop(&mut self) {
        self.log.borrow_mut().push(self.name);
    }
}

fn ch2(c: &mut Checker) {
    chapter("2. Ownership: affine types, borrowing as a compile-time RW lock");

    let first = Peripherals::take();
    let second = Peripherals::take();
    println!(
        "Peripherals::take() -> {}, again -> {}",
        if first.is_some() { "Some" } else { "None" },
        if second.is_some() { "Some" } else { "None" }
    );
    c.check("singleton: first take succeeds", first.is_some());
    c.check("singleton: second take fails", second.is_none());

    // Drop order is LIFO; mem::forget skips Drop entirely (affine, not linear).
    let log = RefCell::new(Vec::new());
    {
        let _a = Guard { name: "uart-clock", log: &log };
        let _b = Guard { name: "spi-clock", log: &log };
        let leaked = Guard { name: "adc-clock", log: &log };
        std::mem::forget(leaked);
    }
    println!("drop log (adc-clock was mem::forget-ed): {:?}", log.borrow());
    c.check("drops run in reverse order", *log.borrow() == ["spi-clock", "uart-clock"]);
    c.check("forget is safe and skips Drop", !log.borrow().contains(&"adc-clock"));

    // RefCell: the same readers-writer discipline, checked at run time.
    let cell = RefCell::new([0u8; 4]);
    let r1 = cell.borrow();
    let r2 = cell.borrow();
    let write_while_reading = cell.try_borrow_mut().is_ok();
    drop((r1, r2));
    let write_after = cell.try_borrow_mut().is_ok();
    let w = cell.borrow_mut();
    let read_while_writing = cell.try_borrow().is_ok();
    drop(w);
    println!(
        "RefCell: write while 2 readers -> {write_while_reading}, after readers gone -> {write_after}, \
         read while writer -> {read_while_writing}"
    );
    c.check("RefCell refuses &mut while & exists", !write_while_reading);
    c.check("RefCell grants &mut once readers end", write_after);
    c.check("RefCell refuses & while &mut exists", !read_while_writing);
}

// ===========================================================================
// CHAPTER 3 — ALGEBRAIC DATA TYPES AND NICHE OPTIMIZATION
// ===========================================================================

// These mirror src/main.rs's enums; here they are only measured.
#[allow(dead_code)]
enum AdcError {
    InvalidChannel,
    NotCalibrated,
}

#[allow(dead_code)]
enum Command {
    Reset,
    SetPwm { channel: u8, duty: u8 },
    ReadTemp,
}

#[allow(dead_code)]
enum ParserState {
    Idle,
    Length,
    Payload { remaining: u8 },
    Checksum,
}

macro_rules! sz {
    ($t:ty) => {
        (stringify!($t), size_of::<$t>())
    };
}

fn ch3(c: &mut Checker) {
    chapter("3. Algebraic data types and niche optimization");
    let rows = [
        sz!(bool),
        sz!(Option<bool>),
        sz!(Option<Option<bool>>),
        sz!(u16),
        sz!(Option<u16>),
        sz!(Option<NonZeroU16>),
        sz!(&u8),
        sz!(Option<&u8>),
        sz!(Option<Box<u32>>),
        sz!(char),
        sz!(Option<char>),
        sz!(Result<u16, AdcError>),
        sz!(Result<(), AdcError>),
        sz!(Command),
        sz!(ParserState),
        sz!(Option<ParserState>),
    ];
    for (name, size) in rows {
        println!("  {name:<24} {size} B");
    }
    // Only the layouts the language documents as guaranteed are asserted.
    c.check("Option<&T> is pointer-sized", size_of::<Option<&u8>>() == size_of::<&u8>());
    c.check("Option<NonZeroU16> is 2 bytes", size_of::<Option<NonZeroU16>>() == 2);
    c.check("Option<Box<T>> is pointer-sized", size_of::<Option<Box<u32>>>() == size_of::<usize>());
    // Cardinality algebra: |Option<T>| = |T| + 1, |(A, B)| = |A| * |B|.
    let card_parser = 1 + 1 + 256 + 1;
    println!("  |ParserState| = 1 + 1 + 256 + 1 = {card_parser} values (only 16 Payload values reachable)");
    c.check("ParserState cardinality", card_parser == 259);
}

// ===========================================================================
// CHAPTER 4 — TRAITS: VTABLES AND FAT POINTERS
// ===========================================================================

trait Sensor {
    fn name(&self) -> &'static str;
    fn read(&mut self) -> i32;
}

struct Thermistor {
    milli_c: i32,
}

struct Potentiometer {
    position: i32,
}

struct NoisyAdc {
    rng: Rng,
    base: i32,
}

impl Sensor for Thermistor {
    fn name(&self) -> &'static str {
        "thermistor"
    }
    fn read(&mut self) -> i32 {
        self.milli_c += 3;
        self.milli_c
    }
}

impl Sensor for Potentiometer {
    fn name(&self) -> &'static str {
        "potentiometer"
    }
    fn read(&mut self) -> i32 {
        self.position
    }
}

impl Sensor for NoisyAdc {
    fn name(&self) -> &'static str {
        "noisy-adc"
    }
    fn read(&mut self) -> i32 {
        self.base + self.rng.below(16) as i32 - 8
    }
}

/// Static dispatch: one monomorphized copy per S.
fn total_static<S: Sensor>(s: &mut S, n: u32) -> i64 {
    (0..n).map(|_| s.read() as i64).sum()
}

/// Dynamic dispatch: one copy, calls through the vtable.
fn total_dyn(s: &mut dyn Sensor, n: u32) -> i64 {
    (0..n).map(|_| s.read() as i64).sum()
}

fn ch4(c: &mut Checker) {
    chapter("4. Traits: dyn dispatch, vtables and fat pointers");
    println!(
        "size_of &Thermistor = {}, &dyn Sensor = {}, Box<dyn Sensor> = {}",
        size_of::<&Thermistor>(),
        size_of::<&dyn Sensor>(),
        size_of::<Box<dyn Sensor>>()
    );
    c.check("&dyn is (data ptr, vtable ptr)", size_of::<&dyn Sensor>() == 2 * size_of::<usize>());

    let make = || -> (Thermistor, Potentiometer, NoisyAdc) {
        (
            Thermistor { milli_c: 21_000 },
            Potentiometer { position: 512 },
            NoisyAdc { rng: Rng(7), base: 2048 },
        )
    };
    let (mut t1, mut p1, mut n1) = make();
    let (mut t2, mut p2, mut n2) = make();
    let static_sums = [total_static(&mut t1, 100), total_static(&mut p1, 100), total_static(&mut n1, 100)];
    let mut bank: [&mut dyn Sensor; 3] = [&mut t2, &mut p2, &mut n2];
    let dyn_sums: Vec<i64> = bank.iter_mut().map(|s| total_dyn(&mut **s, 100)).collect();
    for (s, (a, b)) in bank.iter().zip(static_sums.iter().zip(dyn_sums.iter())) {
        println!("  {:<14} static sum {a:>8}   dyn sum {b:>8}", s.name());
    }
    c.check("static and dyn dispatch agree", static_sums.as_slice() == dyn_sums.as_slice());
}

// ===========================================================================
// CHAPTER 5 — VOLATILE SEMANTICS AND MEMORY-MAPPED I/O
// ===========================================================================

/// A memory-mapped register: interior mutability (hardware changes it
/// behind our back) plus volatile access (every read/write is emitted).
#[repr(transparent)]
struct Reg(UnsafeCell<u32>);

impl Reg {
    const fn new(v: u32) -> Self {
        Reg(UnsafeCell::new(v))
    }

    fn read(&self) -> u32 {
        // SAFETY: the cell is valid and aligned for its whole lifetime, and
        // Reg is !Sync, so no other thread can access it concurrently.
        unsafe { std::ptr::read_volatile(self.0.get()) }
    }

    fn write(&self, v: u32) {
        // SAFETY: as above.
        unsafe { std::ptr::write_volatile(self.0.get(), v) }
    }

    fn modify(&self, f: impl FnOnce(u32) -> u32) {
        self.write(f(self.read()));
    }
}

/// An STM32-style GPIO port block, laid out exactly as the reference
/// manual's register map: `#[repr(C)]` fixes the field order and offsets.
#[repr(C)]
struct GpioRegs {
    moder: Reg,
    otyper: Reg,
    ospeedr: Reg,
    pupdr: Reg,
    idr: Reg,
    odr: Reg,
    bsrr: Reg,
    lckr: Reg,
}

impl GpioRegs {
    fn new() -> Self {
        GpioRegs {
            moder: Reg::new(0),
            otyper: Reg::new(0),
            ospeedr: Reg::new(0),
            pupdr: Reg::new(0),
            idr: Reg::new(0),
            odr: Reg::new(0),
            bsrr: Reg::new(0),
            lckr: Reg::new(0),
        }
    }

    /// Port reset: every register back to its documented reset value.
    fn reset(&self) {
        for r in [&self.moder, &self.otyper, &self.ospeedr, &self.pupdr, &self.odr, &self.bsrr, &self.lckr] {
            r.write(0);
        }
    }

    /// What the SILICON does when firmware writes BSRR: bits 0..15 set ODR
    /// bits, bits 16..31 reset them (set wins), in one bus cycle — no read
    /// by the CPU, so nothing can interleave.
    fn hw_bsrr_write(&self, v: u32) {
        self.bsrr.write(v);
        let set = v & 0xFFFF;
        let reset = v >> 16;
        self.odr.write((self.odr.read() & !reset) | set);
    }
}

/// A register field as a type: SHIFT and WIDTH are checked at compile time
/// (a bad field is a const-evaluation error, not a runtime surprise).
struct Field<const SHIFT: u32, const WIDTH: u32>;

impl<const SHIFT: u32, const WIDTH: u32> Field<SHIFT, WIDTH> {
    const MASK: u32 = {
        assert!(WIDTH >= 1 && SHIFT + WIDTH <= 32, "field does not fit in a u32");
        (u32::MAX >> (32 - WIDTH)) << SHIFT
    };

    fn get(reg: u32) -> u32 {
        (reg & Self::MASK) >> SHIFT
    }

    fn set(reg: u32, v: u32) -> u32 {
        (reg & !Self::MASK) | ((v << SHIFT) & Self::MASK)
    }
}

type Prescaler = Field<4, 4>;
type Enable = Field<0, 1>;
type WholeWord = Field<0, 32>;

fn ch5(c: &mut Checker) {
    chapter("5. Volatile semantics and memory-mapped I/O");

    let offsets = [
        ("MODER", offset_of!(GpioRegs, moder)),
        ("IDR", offset_of!(GpioRegs, idr)),
        ("ODR", offset_of!(GpioRegs, odr)),
        ("BSRR", offset_of!(GpioRegs, bsrr)),
        ("LCKR", offset_of!(GpioRegs, lckr)),
    ];
    let shown: Vec<String> = offsets.iter().map(|(n, o)| format!("{n}@{o:#04x}")).collect();
    println!("register offsets: {}", shown.join(" "));
    c.check("ODR at 0x14", offset_of!(GpioRegs, odr) == 0x14);
    c.check("BSRR at 0x18", offset_of!(GpioRegs, bsrr) == 0x18);
    c.check("block is 32 bytes", size_of::<GpioRegs>() == 32);

    let gpio = GpioRegs::new();
    gpio.reset();

    // Read-modify-write on ODR, with the "ISR" landing between LDR and STR.
    let snapshot = gpio.odr.read(); // main: LDR r0, [ODR]
    gpio.odr.modify(|v| v | 1 << 3); // ISR: sets PA3 (its own RMW)
    gpio.odr.write(snapshot | 1 << 5); // main: ORR + STR — writes stale bits
    let rmw = gpio.odr.read();

    // The same two updates through BSRR: write-only, no read, no race.
    gpio.odr.write(0);
    gpio.hw_bsrr_write(1 << 5); // main
    gpio.hw_bsrr_write(1 << 3); // ISR
    let bsrr = gpio.odr.read();
    gpio.hw_bsrr_write((1 << 3) << 16); // reset PA3 only
    let after_reset = gpio.odr.read();
    println!("ODR after interleaved RMW: {rmw:#06b} (PA3 lost); via BSRR: {bsrr:#06b}; reset PA3 -> {after_reset:#06b}");
    c.check("RMW loses the ISR's bit", rmw == 1 << 5);
    c.check("BSRR keeps both bits", bsrr == (1 << 5) | (1 << 3));
    c.check("BSRR reset half clears only PA3", after_reset == 1 << 5);
    c.check("IDR untouched by output writes", gpio.idr.read() == 0);

    let cr1 = Enable::set(Prescaler::set(0, 0b1010), 1);
    println!(
        "typed fields: cr1 = {cr1:#010b}, prescaler = {}, mask = {:#06x}; WholeWord mask = {:#010x}",
        Prescaler::get(cr1),
        Prescaler::MASK,
        WholeWord::MASK
    );
    c.check("typed field round-trip", Prescaler::get(cr1) == 10 && Enable::get(cr1) == 1);
    c.check("width-32 field is legal (the 1<<32 trap avoided)", WholeWord::MASK == u32::MAX);
}

// ===========================================================================
// CHAPTER 6 — ZERO-SIZED TYPES AND THE TYPE-STATE PATTERN
// ===========================================================================

mod uart_typestate {
    use std::marker::PhantomData;

    pub struct Disabled;
    pub struct Configured;
    pub struct Enabled;

    mod sealed {
        pub trait Sealed {}
    }

    /// The state alphabet. Sealed: no code outside this module can add a
    /// state, so the transition table below is the complete machine.
    pub trait State: sealed::Sealed {
        const NAME: &'static str;
    }

    impl sealed::Sealed for Disabled {}
    impl sealed::Sealed for Configured {}
    impl sealed::Sealed for Enabled {}
    impl State for Disabled {
        const NAME: &'static str = "Disabled";
    }
    impl State for Configured {
        const NAME: &'static str = "Configured";
    }
    impl State for Enabled {
        const NAME: &'static str = "Enabled";
    }

    pub struct Uart<S: State> {
        baud: u32,
        sent: u32,
        _state: PhantomData<S>,
    }

    impl<S: State> Uart<S> {
        pub fn state(&self) -> &'static str {
            S::NAME
        }
        pub fn baud(&self) -> u32 {
            self.baud
        }
        pub fn sent(&self) -> u32 {
            self.sent
        }
        fn to<T: State>(self) -> Uart<T> {
            Uart { baud: self.baud, sent: self.sent, _state: PhantomData }
        }
    }

    // The transition function δ: each impl block lists the edges leaving
    // one state. A missing edge is a missing method — a compile error.
    impl Uart<Disabled> {
        pub fn take() -> Self {
            Uart { baud: 0, sent: 0, _state: PhantomData }
        }
        pub fn configure(mut self, baud: u32) -> Uart<Configured> {
            self.baud = baud;
            self.to()
        }
    }

    impl Uart<Configured> {
        pub fn enable(self) -> Uart<Enabled> {
            self.to()
        }
    }

    impl Uart<Enabled> {
        pub fn write(&mut self, bytes: &[u8]) {
            self.sent += bytes.len() as u32;
        }
        pub fn disable(self) -> Uart<Disabled> {
            self.to()
        }
    }
}

fn ch6(c: &mut Checker) {
    use uart_typestate::{Configured, Disabled, Enabled, Uart};
    chapter("6. Zero-sized types and type-state as a compile-time FSM");

    let u = Uart::<Disabled>::take();
    let mut trace = vec![u.state()];
    let u = u.configure(115_200);
    trace.push(u.state());
    let mut u = u.enable();
    trace.push(u.state());
    u.write(b"hello");
    // u.configure(9600);  // ERROR: no method `configure` on Uart<Enabled>
    let sent = u.sent();
    let baud = u.baud();
    let u = u.disable();
    trace.push(u.state());
    println!("transitions: {}", trace.join(" -> "));
    let frame_us = 5.0 * 10.0 / baud as f64 * 1e6;
    println!("sent {sent} bytes at {baud} baud 8N1 = {frame_us:.1} us on the wire");
    println!(
        "size_of: Disabled={} Uart<Disabled>={} Uart<Configured>={} Uart<Enabled>={} [Enabled; 1024]={}",
        size_of::<Disabled>(),
        size_of::<Uart<Disabled>>(),
        size_of::<Uart<Configured>>(),
        size_of::<Uart<Enabled>>(),
        size_of::<[Enabled; 1024]>()
    );
    c.check("trace", trace == ["Disabled", "Configured", "Enabled", "Disabled"]);
    c.check("state markers are zero-sized", size_of::<[Enabled; 1024]>() == 0);
    c.check("state costs no bytes at run time", size_of::<Uart<Enabled>>() == 2 * size_of::<u32>());
    c.check("5 bytes 8N1 at 115200", (frame_us - 434.03).abs() < 0.01);
}

// ===========================================================================
// CHAPTER 7 — MONOMORPHIZATION VS DYN
// ===========================================================================

trait OutputPin {
    fn set_high(&mut self);
    fn set_low(&mut self);
    fn is_high(&self) -> bool;
}

/// One bit of a simulated ODR.
struct GpioPin {
    odr: u32,
    bit: u8,
}

struct RelayChannel {
    energized: bool,
    clicks: u32,
}

/// An active-low adapter: wraps ANY pin and inverts it, at zero cost.
struct Inverted<P: OutputPin>(P);

/// A test double that records every level it was driven to.
struct RecordingPin {
    trace: Vec<bool>,
}

impl OutputPin for GpioPin {
    fn set_high(&mut self) {
        self.odr |= 1 << self.bit;
    }
    fn set_low(&mut self) {
        self.odr &= !(1 << self.bit);
    }
    fn is_high(&self) -> bool {
        self.odr & (1 << self.bit) != 0
    }
}

impl OutputPin for RelayChannel {
    fn set_high(&mut self) {
        if !self.energized {
            self.clicks += 1;
        }
        self.energized = true;
    }
    fn set_low(&mut self) {
        if self.energized {
            self.clicks += 1;
        }
        self.energized = false;
    }
    fn is_high(&self) -> bool {
        self.energized
    }
}

impl<P: OutputPin> OutputPin for Inverted<P> {
    fn set_high(&mut self) {
        self.0.set_low();
    }
    fn set_low(&mut self) {
        self.0.set_high();
    }
    fn is_high(&self) -> bool {
        !self.0.is_high()
    }
}

impl OutputPin for RecordingPin {
    fn set_high(&mut self) {
        self.trace.push(true);
    }
    fn set_low(&mut self) {
        self.trace.push(false);
    }
    fn is_high(&self) -> bool {
        self.trace.last().copied().unwrap_or(false)
    }
}

fn blink<P: OutputPin>(p: &mut P, n: u32) {
    for _ in 0..n {
        p.set_high();
        p.set_low();
    }
}

fn blink_dyn(p: &mut dyn OutputPin, n: u32) {
    for _ in 0..n {
        p.set_high();
        p.set_low();
    }
}

fn ch7(c: &mut Checker) {
    chapter("7. Generic drivers: monomorphization vs dyn");

    let mut rec = RecordingPin { trace: vec![] };
    blink(&mut rec, 3);
    let mut inv = Inverted(RecordingPin { trace: vec![] });
    blink(&mut inv, 3);
    let mut inv2 = Inverted(Inverted(RecordingPin { trace: vec![] }));
    blink_dyn(&mut inv2, 3);
    let fmt = |t: &[bool]| t.iter().map(|&b| if b { '1' } else { '0' }).collect::<String>();
    println!(
        "recorded: plain {}  Inverted {}  Inverted<Inverted> (via dyn) {}",
        fmt(&rec.trace),
        fmt(&inv.0.trace),
        fmt(&inv2.0 .0.trace)
    );
    c.check("plain trace", rec.trace == [true, false, true, false, true, false]);
    c.check("inverted trace", inv.0.trace.iter().zip(&rec.trace).all(|(a, b)| a != b));
    c.check("double inversion is identity", inv2.0 .0.trace == rec.trace);

    let mut relay = RelayChannel { energized: false, clicks: 0 };
    blink(&mut relay, 4);
    let mut gpio = GpioPin { odr: 0, bit: 5 };
    blink(&mut gpio, 4);
    gpio.set_high();
    println!("relay clicks after 4 blinks: {}; gpio ODR = {:#08b}", relay.clicks, gpio.odr);
    c.check("relay clicked 8 times", relay.clicks == 8 && !relay.is_high());
    c.check("gpio pin high", gpio.is_high() && gpio.odr == 1 << 5);

    // Each instantiation is a distinct function in the binary.
    let addrs = [
        blink::<GpioPin> as *const () as usize,
        blink::<RelayChannel> as *const () as usize,
        blink::<RecordingPin> as *const () as usize,
        blink::<Inverted<RecordingPin>> as *const () as usize,
    ];
    let mut distinct = addrs.to_vec();
    distinct.sort();
    distinct.dedup();
    println!("blink::<P> instantiations: {} distinct code addresses; blink_dyn: 1", distinct.len());
    println!(
        "size_of GpioPin = {}, Inverted<Inverted<GpioPin>> = {} (adapters are free)",
        size_of::<GpioPin>(),
        size_of::<Inverted<Inverted<GpioPin>>>()
    );
    c.check("4 monomorphized copies", distinct.len() == 4);
    c.check("adapter adds no bytes", size_of::<Inverted<Inverted<GpioPin>>>() == size_of::<GpioPin>());
}

// ===========================================================================
// CHAPTER 8 — LOCK-FREE SPSC RING BUFFER (ACQUIRE/RELEASE)
// ===========================================================================

/// Single-producer single-consumer queue. `tail` is written only by the
/// producer, `head` only by the consumer; both are free-running counters
/// (wrapping), so full = (tail - head == N) and no slot is wasted.
struct Spsc<const N: usize> {
    buf: [UnsafeCell<u32>; N],
    head: AtomicUsize,
    tail: AtomicUsize,
}

// SAFETY: slots are handed between exactly one producer and one consumer
// through the Release/Acquire pairs on tail and head (see THEORY.md §8).
unsafe impl<const N: usize> Sync for Spsc<N> {}

struct Producer<'a, const N: usize> {
    q: &'a Spsc<N>,
}

struct Consumer<'a, const N: usize> {
    q: &'a Spsc<N>,
}

impl<const N: usize> Spsc<N> {
    const MASK: usize = {
        assert!(N.is_power_of_two(), "capacity must be a power of two");
        N - 1
    };

    /// `start` lets a test begin near usize::MAX to exercise index wrap.
    fn with_start(start: usize) -> Self {
        Spsc {
            buf: std::array::from_fn(|_| UnsafeCell::new(0)),
            head: AtomicUsize::new(start),
            tail: AtomicUsize::new(start),
        }
    }

    /// `&mut self` proves nobody else holds a handle: the split is affine.
    fn split(&mut self) -> (Producer<'_, N>, Consumer<'_, N>) {
        let q: &Self = self;
        (Producer { q }, Consumer { q })
    }
}

impl<const N: usize> Producer<'_, N> {
    fn push(&mut self, v: u32) -> Result<(), u32> {
        let tail = self.q.tail.load(Ordering::Relaxed); // we own tail
        let head = self.q.head.load(Ordering::Acquire); // sees consumer's reads done
        if tail.wrapping_sub(head) == N {
            return Err(v);
        }
        // SAFETY: slot `tail` is not visible to the consumer until the
        // Release store below; the Acquire above proves it finished with it.
        unsafe { *self.q.buf[tail & Spsc::<N>::MASK].get() = v };
        self.q.tail.store(tail.wrapping_add(1), Ordering::Release); // publish
        Ok(())
    }
}

impl<const N: usize> Consumer<'_, N> {
    fn pop(&mut self) -> Option<u32> {
        let head = self.q.head.load(Ordering::Relaxed); // we own head
        let tail = self.q.tail.load(Ordering::Acquire); // sees producer's write
        if head == tail {
            return None;
        }
        // SAFETY: the Acquire load of tail happens-after the producer's
        // write of this slot; the producer will not touch it again until
        // our Release store of head.
        let v = unsafe { *self.q.buf[head & Spsc::<N>::MASK].get() };
        self.q.head.store(head.wrapping_add(1), Ordering::Release); // free slot
        Some(v)
    }
}

fn ch8(c: &mut Checker) {
    chapter("8. Lock-free SPSC ring buffer with Acquire/Release");

    // Single-threaded: capacity, FIFO order, and index wrap at usize::MAX.
    let mut q = Spsc::<4>::with_start(usize::MAX - 2);
    let (mut p, mut k) = q.split();
    let pushed: Vec<bool> = (10..15).map(|v| p.push(v).is_ok()).collect();
    let first_two = [k.pop(), k.pop()];
    let refill = [p.push(20).is_ok(), p.push(21).is_ok()];
    let mut rest = vec![];
    while let Some(v) = k.pop() {
        rest.push(v);
    }
    println!("pushes into N=4 from usize::MAX-2: {pushed:?}; pops {first_two:?}; refill {refill:?}; drain {rest:?}");
    c.check("5th push reports full", pushed == [true, true, true, true, false]);
    c.check("FIFO across the usize wrap", first_two == [Some(10), Some(11)] && rest == [12, 13, 20, 21]);

    // Two real threads, 2 million items through 64 slots.
    const ITEMS: u32 = 2_000_000;
    let mut q = Spsc::<64>::with_start(0);
    let (mut p, mut k) = q.split();
    let (in_order, sum) = std::thread::scope(|s| {
        s.spawn(move || {
            for v in 0..ITEMS {
                while p.push(v).is_err() {
                    std::hint::spin_loop();
                }
            }
        });
        let consumer = s.spawn(move || {
            let (mut expect, mut sum, mut ok) = (0u32, 0u64, true);
            while expect < ITEMS {
                if let Some(v) = k.pop() {
                    ok &= v == expect;
                    sum += v as u64;
                    expect += 1;
                } else {
                    std::hint::spin_loop();
                }
            }
            (ok, sum)
        });
        consumer.join().unwrap()
    });
    let expected_sum = ITEMS as u64 * (ITEMS as u64 - 1) / 2;
    println!("threaded: {ITEMS} items, in order = {in_order}, sum = {sum} (expected {expected_sum})");
    c.check("threaded SPSC preserves order", in_order);
    c.check("threaded SPSC loses nothing", sum == expected_sum);

    // Sizing: UART at 115200 baud 8N1 delivers a byte every 86.8 us; a main
    // loop that can stall for 1 ms must buffer ceil(1000 / 86.8) bytes.
    let byte_us: f64 = 10.0 / 115_200.0 * 1e6;
    let stall_us: f64 = 1000.0;
    let need = (stall_us / byte_us).ceil() as usize;
    // Event simulation: bytes arrive every byte_us; the consumer is absent
    // for `stall_us`, then drains everything.
    let mut max_occ = 0;
    let mut t = 0.0;
    let mut occ = 0;
    while t < stall_us {
        occ += 1;
        max_occ = max_occ.max(occ);
        t += byte_us;
    }
    println!("UART 115200 8N1: {byte_us:.2} us/byte; 1 ms stall needs {need} slots (simulated peak {max_occ}) -> use 16");
    c.check("sizing formula matches simulation", need == max_occ);
}

// ===========================================================================
// CHAPTER 9 — INTERRUPT LATENCY AND CRITICAL SECTIONS
// ===========================================================================

mod cs {
    use std::marker::PhantomData;
    use std::sync::atomic::{AtomicBool, Ordering};

    /// Simulated PRIMASK: true = interrupts masked.
    static PRIMASK: AtomicBool = AtomicBool::new(false);

    /// Proof that interrupts are masked. Zero-sized, !Send, and only this
    /// module can construct it.
    pub struct CriticalSection {
        _not_send: PhantomData<*const ()>,
    }

    pub fn masked() -> bool {
        PRIMASK.load(Ordering::SeqCst)
    }

    /// cortex_m::interrupt::free: save PRIMASK, mask, run, RESTORE.
    pub fn free<R>(f: impl FnOnce(&CriticalSection) -> R) -> R {
        let was = PRIMASK.swap(true, Ordering::SeqCst);
        let r = f(&CriticalSection { _not_send: PhantomData });
        PRIMASK.store(was, Ordering::SeqCst);
        r
    }

    /// The C idiom: __disable_irq() / __enable_irq() — no save/restore.
    pub fn naive_disable() {
        PRIMASK.store(true, Ordering::SeqCst);
    }
    pub fn naive_enable() {
        PRIMASK.store(false, Ordering::SeqCst);
    }

    /// Data reachable only with a CriticalSection token in hand.
    pub struct Mutex<T>(T);

    impl<T> Mutex<T> {
        pub const fn new(v: T) -> Self {
            Mutex(v)
        }
        pub fn borrow<'cs>(&'cs self, _cs: &'cs CriticalSection) -> &'cs T {
            &self.0
        }
    }
}

/// Monte-Carlo interrupt latency for a main loop made of (cycles, masked)
/// segments: IRQs arrive uniformly in time; a request landing in a masked
/// segment waits for its end; then the core needs `entry` cycles.
fn irq_latency(segments: &[(f64, bool)], entry: f64, n: u32, rng: &mut Rng) -> (f64, f64) {
    let period: f64 = segments.iter().map(|s| s.0).sum();
    let (mut max, mut sum) = (0.0f64, 0.0);
    for _ in 0..n {
        let mut t = rng.unit() * period;
        let mut wait = 0.0;
        for &(len, masked) in segments {
            if t < len {
                if masked {
                    wait = len - t;
                }
                break;
            }
            t -= len;
        }
        let lat = wait + entry;
        max = max.max(lat);
        sum += lat;
    }
    (max, sum / n as f64)
}

fn ch9(c: &mut Checker) {
    chapter("9. Interrupt latency and critical sections");

    // Nesting: the naive idiom re-enables interrupts inside the outer section.
    cs::naive_disable();
    cs::naive_disable();
    cs::naive_enable(); // inner section ends...
    let naive_still_masked = cs::masked(); // ...outer section is now exposed
    cs::naive_enable();
    let nested_ok = cs::free(|_| {
        cs::free(|_| ());
        cs::masked()
    });
    let after = cs::masked();
    println!("naive nested enable leaves outer masked: {naive_still_masked}; free() nested: {nested_ok}; after: {after}");
    c.check("naive idiom unmasks too early", !naive_still_masked);
    c.check("save/restore keeps outer masked", nested_ok);
    c.check("interrupts restored at the end", !after);

    let shared = cs::Mutex::new(RefCell::new(0u32));
    for _ in 0..5 {
        cs::free(|token| *shared.borrow(token).borrow_mut() += 1);
    }
    let v = cs::free(|token| *shared.borrow(token).borrow());
    println!("Mutex<RefCell<u32>> after 5 critical sections: {v}; size_of CriticalSection = {}", size_of::<cs::CriticalSection>());
    c.check("token-guarded counter", v == 5);
    c.check("token is zero-sized", size_of::<cs::CriticalSection>() == 0);

    // Latency: 1000-cycle main loop with one critical section of length L.
    const ENTRY: f64 = 12.0; // Cortex-M3/M4 exception entry, zero wait states
    let mut rng = Rng(0xC0FFEE);
    println!("  CS length | max latency | mean latency | predicted mean 12 + L^2/(2P)");
    for l in [0.0, 40.0, 200.0] {
        let segs = [(1000.0 - l, false), (l, true)];
        let (max, mean) = irq_latency(&segs, ENTRY, 400_000, &mut rng);
        let predicted = ENTRY + l * l / (2.0 * 1000.0);
        println!("  {l:>9.0} | {max:>11.1} | {mean:>12.2} | {predicted:>10.2}");
        c.check("worst case = entry + longest CS", max <= ENTRY + l + 1e-9 && max >= ENTRY + 0.99 * l);
        c.check("mean matches the inspection-paradox formula", (mean - predicted).abs() < 0.02 * predicted);
    }
}

// ===========================================================================
// CHAPTER 10 — DEBOUNCING AS LOW-PASS FILTERING PLUS HYSTERESIS
// ===========================================================================

/// A binary-in, binary-out nonlinear filter; update() returns the current
/// debounced level.
trait Debounce {
    fn name(&self) -> &'static str;
    fn update(&mut self, raw: bool) -> bool;
}

/// The course's algorithm (src/main.rs Ch 10): N consecutive agreeing samples.
struct CounterDebouncer {
    stable: bool,
    candidate: bool,
    count: u8,
    threshold: u8,
}

/// Saturating up/down integrator 0..=max; output flips only at the rails.
struct IntegratorDebouncer {
    acc: u8,
    max: u8,
    out: bool,
}

/// The last 8 raw samples as bits; flip only when all 8 agree.
struct ShiftRegDebouncer {
    history: u8,
    out: bool,
}

/// First-order IIR (EMA, alpha = 2^-k) in Q16, then a Schmitt trigger.
struct EmaSchmitt {
    y: i32,
    k: u32,
    out: bool,
}

impl Debounce for CounterDebouncer {
    fn name(&self) -> &'static str {
        "counter (N=5)"
    }
    fn update(&mut self, raw: bool) -> bool {
        if raw == self.stable {
            self.count = 0;
        } else {
            if raw == self.candidate {
                self.count += 1;
            } else {
                self.candidate = raw;
                self.count = 1;
            }
            if self.count >= self.threshold {
                self.stable = raw;
                self.count = 0;
            }
        }
        self.stable
    }
}

impl Debounce for IntegratorDebouncer {
    fn name(&self) -> &'static str {
        "integrator (0..5)"
    }
    fn update(&mut self, raw: bool) -> bool {
        if raw {
            self.acc = (self.acc + 1).min(self.max);
        } else {
            self.acc = self.acc.saturating_sub(1);
        }
        if self.acc == self.max {
            self.out = true;
        } else if self.acc == 0 {
            self.out = false;
        }
        self.out
    }
}

impl Debounce for ShiftRegDebouncer {
    fn name(&self) -> &'static str {
        "shift register (8)"
    }
    fn update(&mut self, raw: bool) -> bool {
        self.history = (self.history << 1) | raw as u8;
        if self.history == 0xFF {
            self.out = true;
        } else if self.history == 0 {
            self.out = false;
        }
        self.out
    }
}

impl Debounce for EmaSchmitt {
    fn name(&self) -> &'static str {
        "EMA 1/8 + Schmitt"
    }
    fn update(&mut self, raw: bool) -> bool {
        let x = if raw { 65_535 } else { 0 };
        self.y += (x - self.y) >> self.k;
        if self.y > 3 * 65_536 / 4 {
            self.out = true;
        } else if self.y < 65_536 / 4 {
            self.out = false;
        }
        self.out
    }
}

/// Floating-point EMA as a linear Filter, for the frequency-response check.
struct Ema {
    alpha: f64,
    y: f64,
}

impl Filter for Ema {
    fn step(&mut self, x: f64) -> f64 {
        self.y += self.alpha * (x - self.y);
        self.y
    }
}

/// 20 press/release cycles: 150-sample steady phases with 2 % impulse
/// noise, and 8-sample bounce bursts whose probability of showing the new
/// level ramps from 1/9 to 8/9. Returns (samples, index of each true edge).
fn bouncy_button(rng: &mut Rng) -> (Vec<bool>, Vec<usize>) {
    let mut s = Vec::new();
    let mut edges = Vec::new();
    let mut level = false;
    for _ in 0..40 {
        for _ in 0..150 {
            s.push(level ^ (rng.below(100) < 2));
        }
        let new = !level;
        edges.push(s.len());
        for i in 0..8u32 {
            s.push(if rng.below(9) < i + 1 { new } else { level });
        }
        level = new;
    }
    for _ in 0..150 {
        s.push(level ^ (rng.below(100) < 2));
    }
    (s, edges)
}

struct DebounceStats {
    edges: usize,
    mean_latency: f64,
    max_latency: usize,
    state_bytes: usize,
}

/// Generic (static dispatch) evaluation of any Debounce implementor.
fn evaluate<D: Debounce>(mut d: D, samples: &[bool], true_edges: &[usize]) -> (&'static str, DebounceStats) {
    let mut prev = false;
    let mut detected = vec![];
    for (i, &raw) in samples.iter().enumerate() {
        let out = d.update(raw);
        if out != prev {
            detected.push(i);
            prev = out;
        }
    }
    let lat: Vec<usize> = detected.iter().zip(true_edges).map(|(d, t)| d.saturating_sub(*t)).collect();
    let stats = DebounceStats {
        edges: detected.len(),
        mean_latency: lat.iter().sum::<usize>() as f64 / lat.len().max(1) as f64,
        max_latency: lat.iter().copied().max().unwrap_or(0),
        state_bytes: size_of::<D>(),
    };
    (d.name(), stats)
}

fn ch10(c: &mut Checker) {
    chapter("10. Debouncing as low-pass filtering plus hysteresis");

    let mut rng = Rng(2024);
    let (samples, true_edges) = bouncy_button(&mut rng);
    let glitches = {
        // count raw level changes = what a naive edge detector would report
        samples.windows(2).filter(|w| w[0] != w[1]).count() + samples[0] as usize
    };
    println!("{} samples, {} true edges, {} raw transitions", samples.len(), true_edges.len(), glitches);
    let results = [
        evaluate(CounterDebouncer { stable: false, candidate: false, count: 0, threshold: 5 }, &samples, &true_edges),
        evaluate(IntegratorDebouncer { acc: 0, max: 5, out: false }, &samples, &true_edges),
        evaluate(ShiftRegDebouncer { history: 0, out: false }, &samples, &true_edges),
        evaluate(EmaSchmitt { y: 0, k: 3, out: false }, &samples, &true_edges),
    ];
    println!("  {:<20} edges  mean lat  max lat  state", "debouncer");
    for (name, s) in &results {
        println!(
            "  {name:<20} {:>5}  {:>8.2}  {:>7}  {:>3} B",
            s.edges, s.mean_latency, s.max_latency, s.state_bytes
        );
        c.check("debouncer reports exactly the true edges", s.edges == true_edges.len());
    }

    // The EMA's -3 dB point: |H|^2 = a^2 / (1 - 2(1-a)cos w + (1-a)^2) = 1/2.
    let alpha: f64 = 1.0 / 8.0;
    let wc = (1.0 - alpha * alpha / (2.0 * (1.0 - alpha))).acos();
    let f_norm = wc / (2.0 * std::f64::consts::PI);
    let gain = measure_gain(&mut Ema { alpha, y: 0.0 }, f_norm, 400_000);
    println!(
        "EMA alpha=1/8: w_c = {wc:.5} rad/sample = {:.2} Hz at fs = 1 kHz; measured |H| there = {gain:.4}",
        f_norm * 1000.0
    );
    c.check("EMA corner gain is 1/sqrt(2)", (gain - std::f64::consts::FRAC_1_SQRT_2).abs() < 2e-3);
}

// ===========================================================================
// CHAPTER 11 — UART FRAMING, CRC OVER GF(2), SPI MODES
// ===========================================================================

trait Checksum {
    fn name(&self) -> &'static str;
    fn width(&self) -> u32;
    fn compute(&self, data: &[u8]) -> u32;
}

struct Xor8;
struct Sum8;

/// Non-reflected CRC of width 8..=32, by bitwise polynomial long division.
struct CrcMsb {
    name: &'static str,
    width: u32,
    poly: u32,
    init: u32,
    xorout: u32,
}

/// CRC-32/ISO-HDLC (Ethernet, zlib): reflected, poly 0x04C11DB7.
struct Crc32;

impl Checksum for Xor8 {
    fn name(&self) -> &'static str {
        "XOR-8"
    }
    fn width(&self) -> u32 {
        8
    }
    fn compute(&self, data: &[u8]) -> u32 {
        data.iter().fold(0u8, |a, b| a ^ b) as u32
    }
}

impl Checksum for Sum8 {
    fn name(&self) -> &'static str {
        "SUM-8"
    }
    fn width(&self) -> u32 {
        8
    }
    fn compute(&self, data: &[u8]) -> u32 {
        data.iter().fold(0u8, |a, &b| a.wrapping_add(b)) as u32
    }
}

impl Checksum for CrcMsb {
    fn name(&self) -> &'static str {
        self.name
    }
    fn width(&self) -> u32 {
        self.width
    }
    fn compute(&self, data: &[u8]) -> u32 {
        let top = 1u64 << (self.width - 1);
        let mask = (1u64 << self.width) - 1;
        let mut crc = self.init as u64;
        for &b in data {
            crc ^= (b as u64) << (self.width - 8);
            for _ in 0..8 {
                crc = if crc & top != 0 { (crc << 1) ^ self.poly as u64 } else { crc << 1 } & mask;
            }
        }
        ((crc ^ self.xorout as u64) & mask) as u32
    }
}

impl Checksum for Crc32 {
    fn name(&self) -> &'static str {
        "CRC-32"
    }
    fn width(&self) -> u32 {
        32
    }
    fn compute(&self, data: &[u8]) -> u32 {
        let mut crc = !0u32;
        for &b in data {
            crc ^= b as u32;
            for _ in 0..8 {
                crc = if crc & 1 != 0 { (crc >> 1) ^ 0xEDB8_8320 } else { crc >> 1 };
            }
        }
        !crc
    }
}

const CRC8: CrcMsb = CrcMsb { name: "CRC-8/SMBUS", width: 8, poly: 0x07, init: 0, xorout: 0 };
const CRC16: CrcMsb = CrcMsb { name: "CRC-16/CCITT-FALSE", width: 16, poly: 0x1021, init: 0xFFFF, xorout: 0 };
const XMODEM: CrcMsb = CrcMsb { name: "CRC-16/XMODEM", width: 16, poly: 0x1021, init: 0, xorout: 0 };

/// Remainder of polynomial division over GF(2); bit i = coefficient of x^i.
fn gf2_mod(mut dividend: u128, divisor: u128) -> u128 {
    let dlen = 128 - divisor.leading_zeros();
    loop {
        let len = 128 - dividend.leading_zeros();
        if len < dlen {
            return dividend;
        }
        dividend ^= divisor << (len - dlen);
    }
}

/// A copy of src/main.rs's FrameParser logic ([0x7E][len][payload][xor]),
/// plus the inter-byte timeout reset production parsers add.
#[derive(Clone, Copy, PartialEq)]
enum Phase {
    Idle,
    Length,
    Payload(u8),
    Check,
}

struct Framer {
    phase: Phase,
    buf: Vec<u8>,
}

impl Framer {
    fn new() -> Self {
        Framer { phase: Phase::Idle, buf: vec![] }
    }

    fn push(&mut self, b: u8) -> Option<Vec<u8>> {
        match self.phase {
            Phase::Idle if b == 0x7E => self.phase = Phase::Length,
            Phase::Idle => {}
            Phase::Length if b == 0 || b > 16 => self.phase = Phase::Idle,
            Phase::Length => {
                self.buf.clear();
                self.phase = Phase::Payload(b);
            }
            Phase::Payload(n) => {
                self.buf.push(b);
                self.phase = if n == 1 { Phase::Check } else { Phase::Payload(n - 1) };
            }
            Phase::Check => {
                self.phase = Phase::Idle;
                if self.buf.iter().fold(0, |a, x| a ^ x) == b {
                    return Some(self.buf.clone());
                }
            }
        }
        None
    }

    /// Called when the line has been idle longer than ~1.5 character times.
    fn timeout(&mut self) {
        self.phase = Phase::Idle;
    }
}

fn flip(msg: &[u8], bit: usize) -> Vec<u8> {
    let mut m = msg.to_vec();
    m[bit / 8] ^= 0x80 >> (bit % 8);
    m
}

/// Line level of a back-to-back 8N1 stream at time t (receiver bit units).
fn uart_line(bytes: &[u8], t0: f64, tb: f64, t: f64) -> bool {
    if t < t0 {
        return true;
    }
    let k = ((t - t0) / tb).floor() as usize;
    let (frame, bit) = (k / 10, k % 10);
    if frame >= bytes.len() {
        return true;
    }
    match bit {
        0 => false,
        1..=8 => (bytes[frame] >> (bit - 1)) & 1 == 1,
        _ => true,
    }
}

/// 16x-oversampling receiver: hunt the falling edge, check the start bit
/// at its centre, sample data at centres, require a high stop bit.
fn uart_receive(bytes: &[u8], t0: f64, tb: f64) -> Vec<Result<u8, ()>> {
    let level = |tick: i64| uart_line(bytes, t0, tb, tick as f64 / 16.0);
    let mut out = vec![];
    let mut tick: i64 = 0;
    let end = ((t0 + tb * 10.0 * bytes.len() as f64 + 2.0) * 16.0) as i64;
    while tick < end && out.len() < bytes.len() {
        if level(tick) {
            tick += 1;
            continue;
        }
        if level(tick + 8) {
            tick += 1; // glitch, not a start bit
            continue;
        }
        let mut v = 0u8;
        for bit in 0..8 {
            if level(tick + 8 + 16 * (bit + 1)) {
                v |= 1 << bit;
            }
        }
        let stop_tick = tick + 8 + 16 * 9;
        out.push(if level(stop_tick) { Ok(v) } else { Err(()) });
        tick = stop_tick; // resume hunting from the stop-bit sample
    }
    out
}

/// True when all 256 byte values, at 16 sub-tick start phases, decode.
fn uart_ok(tb: f64) -> bool {
    let bytes: Vec<u8> = (0..=255).collect();
    (0..16).all(|ph| {
        let rx = uart_receive(&bytes, 1.0 + ph as f64 / 256.0, tb);
        rx.len() == bytes.len() && rx.iter().zip(&bytes).all(|(r, b)| *r == Ok(*b))
    })
}

trait SpiMode {
    const CPOL: bool;
    const CPHA: bool;
}
struct Mode0;
struct Mode1;
struct Mode2;
struct Mode3;
impl SpiMode for Mode0 {
    const CPOL: bool = false;
    const CPHA: bool = false;
}
impl SpiMode for Mode1 {
    const CPOL: bool = false;
    const CPHA: bool = true;
}
impl SpiMode for Mode2 {
    const CPOL: bool = true;
    const CPHA: bool = false;
}
impl SpiMode for Mode3 {
    const CPOL: bool = true;
    const CPHA: bool = true;
}

/// One SCLK edge as seen on the wire.
struct Edge {
    rising: bool,
    mosi: bool,        // MOSI value after the edge
    master_samples: bool, // true: data stable here; false: master shifts here
}

/// Master waveform for one byte, MSB first: 16 edges alternating
/// leading/trailing. CPHA=0 samples on leading, shifts on trailing;
/// CPHA=1 shifts on leading, samples on trailing.
fn spi_master<M: SpiMode>(byte: u8) -> Vec<Edge> {
    let mut edges = vec![];
    for i in (0..8).rev() {
        let bit = (byte >> i) & 1 == 1;
        let next = if i > 0 { (byte >> (i - 1)) & 1 == 1 } else { false };
        let leading_rising = !M::CPOL;
        if M::CPHA {
            edges.push(Edge { rising: leading_rising, mosi: bit, master_samples: false });
            edges.push(Edge { rising: !leading_rising, mosi: bit, master_samples: true });
        } else {
            edges.push(Edge { rising: leading_rising, mosi: bit, master_samples: true });
            edges.push(Edge { rising: !leading_rising, mosi: next, master_samples: false });
        }
    }
    edges
}

/// A device samples MOSI on rising edges iff CPOL == CPHA. Returns the
/// received byte, or None if any sample fell on an edge where MOSI changes
/// (a setup/hold violation: the value read is a race).
fn spi_device<D: SpiMode>(edges: &[Edge]) -> Option<u8> {
    let samples_rising = D::CPOL == D::CPHA;
    let mut v = 0u8;
    for e in edges.iter().filter(|e| e.rising == samples_rising) {
        if !e.master_samples {
            return None;
        }
        v = (v << 1) | e.mosi as u8;
    }
    Some(v)
}

fn spi_pair<M: SpiMode, D: SpiMode>(byte: u8) -> Option<u8> {
    spi_device::<D>(&spi_master::<M>(byte))
}

macro_rules! spi_row {
    ($m:ty, $b:expr) => {
        [
            spi_pair::<$m, Mode0>($b),
            spi_pair::<$m, Mode1>($b),
            spi_pair::<$m, Mode2>($b),
            spi_pair::<$m, Mode3>($b),
        ]
    };
}

fn ch11(c: &mut Checker) {
    chapter("11. Protocols: CRC over GF(2), UART timing tolerance, SPI modes");

    let check_msg = b"123456789";
    let algos: [&dyn Checksum; 6] = [&Xor8, &Sum8, &CRC8, &CRC16, &XMODEM, &Crc32];
    let catalog = [0x31u32, 0xDD, 0xF4, 0x29B1, 0x31C3, 0xCBF4_3926];
    print!("check values of \"123456789\":");
    for (a, want) in algos.iter().zip(catalog) {
        let got = a.compute(check_msg);
        print!(" {}={got:#x}", a.name());
        c.check("catalogue check value", got == want);
    }
    println!();

    // CRC = remainder of M(x) * x^8 divided by G(x) = x^8 + x^2 + x + 1.
    let m = check_msg.iter().fold(0u128, |acc, &b| (acc << 8) | b as u128);
    let rem = gf2_mod(m << 8, 0x107);
    println!("GF(2) long division: (M(x) * x^8) mod 0x107 = {rem:#x}");
    c.check("bitwise CRC == polynomial remainder", rem as u32 == CRC8.compute(check_msg));

    // Table-driven CRC-8: precompute the image of each byte.
    let table: Vec<u8> = (0..=255u8).map(|b| CRC8.compute(&[b]) as u8).collect();
    let crc8_table = |d: &[u8]| d.iter().fold(0u8, |crc, &b| table[(crc ^ b) as usize]);
    let mut rng = Rng(11);
    let mut table_ok = true;
    let mut linear_ok = true;
    let mut affine_ok = true;
    for _ in 0..2000 {
        let len = 1 + rng.below(32) as usize;
        let a: Vec<u8> = (0..len).map(|_| rng.next_u32() as u8).collect();
        let b: Vec<u8> = (0..len).map(|_| rng.next_u32() as u8).collect();
        let ab: Vec<u8> = a.iter().zip(&b).map(|(x, y)| x ^ y).collect();
        let zero = vec![0u8; len];
        table_ok &= crc8_table(&a) as u32 == CRC8.compute(&a);
        linear_ok &= CRC8.compute(&ab) == CRC8.compute(&a) ^ CRC8.compute(&b);
        affine_ok &= CRC16.compute(&ab) == CRC16.compute(&a) ^ CRC16.compute(&b) ^ CRC16.compute(&zero);
    }
    println!("table-driven == bitwise: {table_ok}; CRC-8 linear: {linear_ok}; CRC-16 (init FFFF) affine: {affine_ok}");
    c.check("table CRC", table_ok);
    c.check("CRC-8 linearity", linear_ok);
    c.check("CRC-16 affinity", affine_ok);

    // Error detection on an 8-byte message (64 data bits).
    let msg: Vec<u8> = (0..8).map(|_| rng.next_u32() as u8).collect();
    println!("  undetected errors in 8 data bytes:");
    println!("  {:<20} {:>6} {:>8} {:>9} {:>10} {:>12} {:>11}", "check", "1-bit", "2-bit", "burst<=8", "burst=9", "burst 10-12", "random 2e5");
    for a in algos {
        let good = a.compute(&msg);
        let undetected = |e: &[u8]| {
            let bad: Vec<u8> = msg.iter().zip(e).map(|(m, x)| m ^ x).collect();
            a.compute(&bad) == good
        };
        let one = (0..64).filter(|&i| a.compute(&flip(&msg, i)) == good).count();
        let mut two = 0;
        for i in 0..64 {
            for j in i + 1..64 {
                if a.compute(&flip(&flip(&msg, i), j)) == good {
                    two += 1;
                }
            }
        }
        // bursts: first and last bit of the window flipped, inside arbitrary
        let burst = |len: usize| -> (usize, usize) {
            let (mut und, mut tot) = (0, 0);
            for start in 0..=64 - len {
                for inner in 0..(1u64 << (len - 2)) {
                    let pat: u64 = (1u64 << (len - 1)) | (inner << 1) | 1;
                    let e = (pat << (64 - len - start)).to_be_bytes();
                    tot += 1;
                    if undetected(&e) {
                        und += 1;
                    }
                }
            }
            (und, tot)
        };
        let short: usize = (2..=8).map(|l| burst(l).0).sum();
        let (u9, t9) = burst(9);
        let (mut u10, mut t10) = (0, 0);
        for l in 10..=12 {
            let (u, t) = burst(l);
            u10 += u;
            t10 += t;
        }
        let mut r = Rng(99);
        let mut rand_und = 0;
        for _ in 0..200_000 {
            let e = r.next_u32() as u64 | ((r.next_u32() as u64) << 32);
            if e != 0 && undetected(&e.to_be_bytes()) {
                rand_und += 1;
            }
        }
        println!(
            "  {:<20} {:>6} {:>8} {:>9} {:>10} {:>12} {:>11}",
            a.name(),
            one,
            two,
            short,
            format!("{:.5}", u9 as f64 / t9 as f64),
            format!("{:.5}", u10 as f64 / t10 as f64),
            format!("{:.5}", rand_und as f64 / 200_000.0)
        );
        if a.name().starts_with("CRC") {
            let r = a.width();
            c.check("CRC catches all 1- and 2-bit errors", one == 0 && two == 0);
            c.check("CRC catches all bursts <= width", short == 0);
            if r == 8 {
                c.check("burst r+1 escapes at 2^-(r-1)", (u9 as f64 / t9 as f64 - 1.0 / 128.0).abs() < 1e-3);
                c.check("longer bursts escape near 2^-r", (u10 as f64 / t10 as f64 - 1.0 / 256.0).abs() < 1e-3);
                c.check("random errors escape near 2^-r", (rand_und as f64 / 2e5 - 1.0 / 256.0).abs() < 5e-4);
            }
        }
        if a.name() == "XOR-8" {
            c.check("XOR-8 misses 8 columns x C(8,2) double errors", two == 8 * 28);
        }
    }

    // A truncated frame followed (after a line-idle gap) by a good frame.
    let truncated = [0x7E, 3, b'a'];
    let good = [0x7E, 2, b'o', b'k', b'o' ^ b'k'];
    let mut plain = Framer::new();
    let mut with_timeout = Framer::new();
    let mut got_plain = 0;
    let mut got_timeout = 0;
    for &b in &truncated {
        plain.push(b);
        with_timeout.push(b);
    }
    with_timeout.timeout(); // the idle gap is noticed
    for &b in &good {
        got_plain += plain.push(b).is_some() as u32;
        got_timeout += with_timeout.push(b).is_some() as u32;
    }
    println!("truncated frame then a good frame: frames recovered without timeout = {got_plain}, with timeout = {got_timeout}");
    c.check("truncation swallows the next frame", got_plain == 0);
    c.check("inter-byte timeout recovers it", got_timeout == 1);

    // UART: largest TX/RX bit-time mismatch with zero errors (0.1 % steps).
    let mut slow = 0.0;
    let mut fast = 0.0;
    for step in 1..=80 {
        let e = step as f64 / 1000.0;
        if slow == 0.0 && !uart_ok(1.0 + e) {
            slow = e - 0.001;
        }
        if fast == 0.0 && !uart_ok(1.0 - e) {
            fast = e - 0.001;
        }
    }
    println!(
        "UART 8N1, 16x oversampling, back-to-back frames: tolerates TX bit {:.1} % long and {:.1} % short \
         (bounds 0.5/9 = {:.2} %, (0.5-1/16)/10 = {:.2} %)",
        slow * 100.0,
        fast * 100.0,
        0.5 / 9.0 * 100.0,
        (0.5 - 1.0 / 16.0) / 10.0 * 100.0
    );
    c.check("slow-TX tolerance within the analytic bound", slow <= 0.5 / 9.0 && slow > 0.05);
    c.check("fast-TX tolerance within the analytic bound", fast <= 0.4375 / 10.0 && fast > 0.04);

    // SPI: every master mode against every device mode.
    let b = 0xB2u8;
    let matrix = [spi_row!(Mode0, b), spi_row!(Mode1, b), spi_row!(Mode2, b), spi_row!(Mode3, b)];
    println!("SPI master (rows) vs device (cols), sending {b:#04x}:");
    for (m, row) in matrix.iter().enumerate() {
        let cells: Vec<String> = row
            .iter()
            .map(|r| match r {
                Some(v) => format!("{v:#04x}"),
                None => "race".to_string(),
            })
            .collect();
        println!("  mode {m}: {}", cells.join("  "));
        for (d, r) in row.iter().enumerate() {
            let same_edge = (m == 0 || m == 3) == (d == 0 || d == 3);
            c.check("SPI compatibility = same sampling edge", r.is_some() == same_edge);
            if let Some(v) = r {
                c.check("compatible SPI pair receives the byte", *v == b);
            }
        }
    }
}

// ===========================================================================
// CHAPTER 12 — FIXED POINT: Q FORMATS, QUANTIZATION, BIQUAD, CORDIC
// ===========================================================================

fn quantize_round(x: f64, frac: u32) -> i64 {
    (x * (1u64 << frac) as f64).round() as i64
}

fn quantize_floor(x: f64, frac: u32) -> i64 {
    (x * (1u64 << frac) as f64).floor() as i64
}

/// RBJ cookbook low-pass coefficients [b0 b1 b2], [a1 a2], normalised a0=1.
fn rbj_lowpass(f0: f64, fs: f64, q: f64) -> ([f64; 3], [f64; 2]) {
    let w0 = 2.0 * std::f64::consts::PI * f0 / fs;
    let (s, cw) = w0.sin_cos();
    let alpha = s / (2.0 * q);
    let a0 = 1.0 + alpha;
    let b0 = (1.0 - cw) / 2.0 / a0;
    ([b0, 2.0 * b0, b0], [-2.0 * cw / a0, (1.0 - alpha) / a0])
}

struct BiquadF64 {
    b: [f64; 3],
    a: [f64; 2],
    x: [f64; 2],
    y: [f64; 2],
}

/// Direct Form I in fixed point. Input arrives as Q1.15; coefficients have
/// `frac` fraction bits; the delay-line state has `state` fraction bits
/// (15 = a plain q15 filter, 31 = q31 state as in CMSIS-DSP's 32x64 DF1).
/// One wide accumulator (i128 here; SMLAL's 64 bits on a Cortex-M4 when
/// the formats are chosen to fit), one rounding per output, saturation.
struct BiquadQ {
    b: [i64; 3],
    a: [i64; 2],
    frac: u32,
    state: u32,
    x: [i64; 2],
    y: [i64; 2],
}

impl BiquadF64 {
    fn new(b: [f64; 3], a: [f64; 2]) -> Self {
        BiquadF64 { b, a, x: [0.0; 2], y: [0.0; 2] }
    }
}

impl BiquadQ {
    fn new(b: [f64; 3], a: [f64; 2], frac: u32, state: u32) -> Self {
        BiquadQ {
            b: b.map(|v| quantize_round(v, frac)),
            a: a.map(|v| quantize_round(v, frac)),
            frac,
            state,
            x: [0; 2],
            y: [0; 2],
        }
    }

    fn dc_gain(&self) -> f64 {
        let one = (1i64 << self.frac) as f64;
        (self.b.iter().sum::<i64>() as f64 / one) / (1.0 + (self.a[0] + self.a[1]) as f64 / one)
    }
}

impl Filter for BiquadF64 {
    fn step(&mut self, x: f64) -> f64 {
        let y = self.b[0] * x + self.b[1] * self.x[0] + self.b[2] * self.x[1] - self.a[0] * self.y[0] - self.a[1] * self.y[1];
        self.x = [x, self.x[0]];
        self.y = [y, self.y[0]];
        y
    }
}

impl Filter for BiquadQ {
    fn step(&mut self, x: f64) -> f64 {
        let q15 = (x * 32768.0).round().clamp(-32768.0, 32767.0) as i64;
        let xs = q15 << (self.state - 15); // Q1.15 -> state format, exact
        let mac = |c: i64, v: i64| c as i128 * v as i128;
        let acc = mac(self.b[0], xs) + mac(self.b[1], self.x[0]) + mac(self.b[2], self.x[1])
            - mac(self.a[0], self.y[0])
            - mac(self.a[1], self.y[1]);
        let full = 1i128 << self.state;
        let y = ((acc + (1i128 << (self.frac - 1))) >> self.frac).clamp(-full, full - 1) as i64;
        self.x = [xs, self.x[0]];
        self.y = [y, self.y[0]];
        y as f64 / full as f64
    }
}

/// CORDIC in rotation mode, Q2.30: rotate (K, 0) by theta using only
/// shifts and adds. Returns (cos, sin) in Q2.30. |theta| <= pi/2.
fn cordic(theta: i64, iters: usize, atan: &[i64], k: i64) -> (i64, i64) {
    let (mut x, mut y, mut z) = (k, 0i64, theta);
    for (i, &at) in atan.iter().enumerate().take(iters) {
        let (dx, dy) = (y >> i, x >> i);
        if z >= 0 {
            x -= dx;
            y += dy;
            z -= at;
        } else {
            x += dx;
            y -= dy;
            z += at;
        }
    }
    (x, y)
}

fn ch12(c: &mut Checker) {
    chapter("12. Fixed point: quantization noise, a Q15 biquad, CORDIC");

    // Quantization error statistics: rounding is zero-mean with variance
    // Δ²/12; truncation (floor) is biased by -Δ/2.
    let mut rng = Rng(12);
    for frac in [8u32, 15] {
        let delta = 1.0 / (1u64 << frac) as f64;
        let n = 200_000;
        let (mut m_r, mut v_r, mut m_f) = (0.0, 0.0, 0.0);
        for _ in 0..n {
            let x = rng.unit() * 2.0 - 1.0;
            let er = quantize_round(x, frac) as f64 * delta - x;
            let ef = quantize_floor(x, frac) as f64 * delta - x;
            m_r += er;
            v_r += er * er;
            m_f += ef;
        }
        let (m_r, v_r, m_f) = (m_r / n as f64, v_r / n as f64, m_f / n as f64);
        println!(
            "Q.{frac}: round mean {:+.4} Δ, var {:.4} Δ²/12; floor mean {:+.4} Δ",
            m_r / delta,
            v_r / (delta * delta / 12.0),
            m_f / delta
        );
        c.check("rounding error variance = Δ²/12", (v_r / (delta * delta / 12.0) - 1.0).abs() < 0.03);
        c.check("rounding is unbiased", (m_r / delta).abs() < 0.01);
        c.check("floor is biased by -Δ/2", (m_f / delta + 0.5).abs() < 0.01);
    }

    // SQNR of a full-scale sine: 6.02 b + 1.76 dB.
    println!("  bits | SQNR measured | 6.02b + 1.76");
    for bits in [8u32, 12, 16] {
        let full = (1i64 << (bits - 1)) as f64;
        let amp = (full - 1.0) / full;
        let (mut ps, mut pe) = (0.0, 0.0);
        for k in 0..200_000 {
            let x = amp * (2.0 * std::f64::consts::PI * 0.012_345_678_9 * k as f64).sin();
            let q = (x * full).round() / full;
            ps += x * x;
            pe += (q - x) * (q - x);
        }
        let measured = db(ps / pe);
        let theory = 6.02 * bits as f64 + 1.76;
        println!("  {bits:>4} | {measured:>10.2} dB | {theory:>8.2} dB");
        c.check("SQNR follows 6.02b + 1.76", (measured - theory).abs() < 0.5);
    }

    // Biquad low-pass at fs = 48 kHz, Q = 1/sqrt(2). Both the reference and
    // the fixed-point filter see the same Q1.15 input, so the SNR isolates
    // the filter's own arithmetic.
    println!("  f0       coeffs state  DC gain   pole radius  output SNR vs f64");
    let mut rows = vec![];
    for (f0, frac, state) in [(1000.0, 14u32, 15u32), (1000.0, 30, 15), (100.0, 14, 15), (100.0, 30, 15), (100.0, 30, 31)] {
        let (b, a) = rbj_lowpass(f0, 48_000.0, std::f64::consts::FRAC_1_SQRT_2);
        let mut fixed = BiquadQ::new(b, a, frac, state);
        let mut reference = BiquadF64::new(b, a);
        let mut noise = Rng(48);
        let (mut ps, mut pe) = (0.0, 0.0);
        for _ in 0..96_000 {
            let x = ((noise.unit() - 0.5) * 0.5 * 32768.0).round() / 32768.0;
            let yr = reference.step(x);
            let yq = fixed.step(x);
            ps += yr * yr;
            pe += (yq - yr) * (yq - yr);
        }
        let r = (fixed.a[1] as f64 / (1i64 << frac) as f64).sqrt();
        let snr = db(ps / pe);
        println!("  {f0:>5.0} Hz  Q{frac:<5} Q{state:<4} {:>7.4}   {r:.6}     {snr:>6.1} dB", fixed.dc_gain());
        rows.push((fixed.dc_gain(), snr));
    }
    let r_exact = rbj_lowpass(100.0, 48_000.0, std::f64::consts::FRAC_1_SQRT_2).1[1].sqrt();
    println!("  exact pole radius at 100 Hz: {r_exact:.6}");
    c.check("1 kHz Q14 DC gain within 1 %", (rows[0].0 - 1.0).abs() < 0.01);
    c.check("100 Hz Q14 DC gain badly off", (rows[2].0 - 1.0).abs() > 0.1);
    c.check("Q30 coefficients fix the 100 Hz DC gain", (rows[3].0 - 1.0).abs() < 1e-4);
    c.check("q15 state limits SNR at 100 Hz", rows[3].1 < 20.0);
    c.check("q31 state restores it", rows[4].1 > rows[3].1 + 60.0);

    // The fixed-point filter is also a Filter: measure its response.
    let (b, a) = rbj_lowpass(1000.0, 48_000.0, std::f64::consts::FRAC_1_SQRT_2);
    let g_fc = measure_gain(&mut BiquadQ::new(b, a, 30, 31), 1000.0 / 48_000.0, 96_000);
    println!("  Q30 biquad measured |H(f0)| = {g_fc:.4} (Butterworth: 0.7071)");
    c.check("Butterworth -3 dB at f0", (g_fc - std::f64::consts::FRAC_1_SQRT_2).abs() < 2e-3);

    // CORDIC: atan table and gain K computed here; firmware stores them as consts.
    let one = (1i64 << 30) as f64;
    let atan: Vec<i64> = (0..30).map(|i| ((2f64.powi(-i)).atan() * one).round() as i64).collect();
    println!("  CORDIC iters | max |sin err| | max |cos err|");
    let mut errs = vec![];
    for iters in [8usize, 12, 16, 20, 24, 30] {
        let k: f64 = (0..iters).map(|i| 1.0 / (1.0 + 4f64.powi(-(i as i32))).sqrt()).product();
        let kq = (k * one).round() as i64;
        let (mut es, mut ec) = (0.0f64, 0.0f64);
        for j in 0..=4096 {
            let th = -std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * j as f64 / 4096.0;
            let (cq, sq) = cordic((th * one).round() as i64, iters, &atan, kq);
            es = es.max((sq as f64 / one - th.sin()).abs());
            ec = ec.max((cq as f64 / one - th.cos()).abs());
        }
        println!("  {iters:>12} | {es:>13.3e} | {ec:>13.3e}");
        errs.push(es.max(ec));
    }
    c.check("CORDIC gains ~1 bit per iteration", errs[2] < errs[0] / 100.0);
    // floor: n truncated shifts each lose < 2^-30, so ~n * 2^-30 = 2.8e-8
    c.check("30-iteration CORDIC within n * 2^-30", errs[5] < 30.0 / one);
}

// ===========================================================================
// CHAPTER 13 — SENSOR DRIVER: TWO'S COMPLEMENT, MOCK BUSES, PULL-UPS
// ===========================================================================

#[derive(Debug, PartialEq, Clone, Copy)]
enum BusError {
    Nack,
    ArbitrationLost,
}

trait I2cBus {
    fn write_read(&mut self, addr: u8, tx: &[u8], rx: &mut [u8]) -> Result<(), BusError>;
}

/// A TMP102 model: 12-bit two's-complement temperature, left-justified.
struct Tmp102Model {
    raw12: i16,
}

/// A scripted mock: each expected transaction (addr, tx) returns `rx`.
/// Any deviation is recorded as a failure (embedded-hal-mock style).
struct MockBus {
    script: Vec<(u8, Vec<u8>, Vec<u8>)>,
    pos: usize,
    mismatches: u32,
}

/// Fault-injecting decorator: every `period`-th transaction loses
/// arbitration. Wraps ANY bus.
struct FlakyBus<B: I2cBus> {
    inner: B,
    period: u32,
    count: u32,
}

impl I2cBus for Tmp102Model {
    fn write_read(&mut self, addr: u8, tx: &[u8], rx: &mut [u8]) -> Result<(), BusError> {
        if addr != 0x48 {
            return Err(BusError::Nack);
        }
        if tx == [0x00] && rx.len() == 2 {
            let word = (self.raw12 << 4) as u16;
            rx.copy_from_slice(&word.to_be_bytes());
        }
        Ok(())
    }
}

impl I2cBus for MockBus {
    fn write_read(&mut self, addr: u8, tx: &[u8], rx: &mut [u8]) -> Result<(), BusError> {
        let Some((a, t, r)) = self.script.get(self.pos) else {
            self.mismatches += 1;
            return Err(BusError::Nack);
        };
        if *a != addr || t.as_slice() != tx || r.len() != rx.len() {
            self.mismatches += 1;
        }
        rx.copy_from_slice(&r[..rx.len().min(r.len())]);
        self.pos += 1;
        Ok(())
    }
}

impl<B: I2cBus> I2cBus for FlakyBus<B> {
    fn write_read(&mut self, addr: u8, tx: &[u8], rx: &mut [u8]) -> Result<(), BusError> {
        self.count += 1;
        if self.count.is_multiple_of(self.period) {
            return Err(BusError::ArbitrationLost);
        }
        self.inner.write_read(addr, tx, rx)
    }
}

struct Tmp102<B: I2cBus> {
    bus: B,
    addr: u8,
}

impl<B: I2cBus> Tmp102<B> {
    /// Sign-correct decode: reassemble the 16-bit word, then an ARITHMETIC
    /// shift right by 4 sign-extends the 12-bit value.
    fn read_millicelsius(&mut self) -> Result<i32, BusError> {
        let mut rx = [0u8; 2];
        self.bus.write_read(self.addr, &[0x00], &mut rx)?;
        let raw = i16::from_be_bytes(rx) >> 4;
        Ok(raw as i32 * 625 / 10)
    }

    /// Retries only the transient error; NACK means nobody is there.
    fn read_with_retry(&mut self, tries: u32) -> (Result<i32, BusError>, u32) {
        let mut attempt = 0;
        loop {
            attempt += 1;
            match self.read_millicelsius() {
                Err(BusError::ArbitrationLost) if attempt < tries => continue,
                other => return (other, attempt),
            }
        }
    }
}

/// The decode src/main.rs used before the fix: unsigned, so negative
/// temperatures came out near +256 °C.
fn unsigned_decode(rx: [u8; 2]) -> i32 {
    let raw = ((rx[0] as u16) << 4) | ((rx[1] as u16) >> 4);
    raw as i32 * 625 / 10
}

fn ch13(c: &mut Checker) {
    chapter("13. Sensor driver: two's complement, mock and faulty buses");

    // Datasheet table (TMP102, 12-bit mode): raw -> °C.
    let table: [(i16, i32); 7] = [
        (0x7FF, 127_937),
        (0x190, 25_000),
        (0x004, 250),
        (0x000, 0),
        (0xFFF, -62),
        (0xE70, -25_000),
        (0xC90, -55_000),
    ];
    for (raw12, want) in table {
        // sign-extend the 12-bit table value into the model
        let signed = (raw12 << 4) >> 4;
        let mut dev = Tmp102 { bus: Tmp102Model { raw12: signed }, addr: 0x48 };
        let got = dev.read_millicelsius().unwrap();
        let word = ((signed << 4) as u16).to_be_bytes();
        println!("  raw {raw12:#05x} -> {got:>8} m°C (unsigned decode would say {:>7})", unsigned_decode(word));
        c.check("TMP102 datasheet decode", got == want);
    }

    // A scripted mock pins down the exact bus traffic of the driver.
    let mock = MockBus { script: vec![(0x48, vec![0x00], vec![0xE7, 0x00]), (0x48, vec![0x00], vec![0x19, 0x00])], pos: 0, mismatches: 0 };
    let mut dev = Tmp102 { bus: mock, addr: 0x48 };
    let r1 = dev.read_millicelsius();
    let r2 = dev.read_millicelsius();
    println!("mock bus: {r1:?}, {r2:?}; script consumed {}/2, mismatches {}", dev.bus.pos, dev.bus.mismatches);
    c.check("mock readings", r1 == Ok(-25_000) && r2 == Ok(25_000));
    c.check("mock script fully consumed, no mismatches", dev.bus.pos == 2 && dev.bus.mismatches == 0);

    // The same driver over a decorator that fails every 3rd transaction.
    let flaky = FlakyBus { inner: Tmp102Model { raw12: 0x150 }, period: 3, count: 0 };
    let mut dev = Tmp102 { bus: flaky, addr: 0x48 };
    let attempts: Vec<u32> = (0..4).map(|_| dev.read_with_retry(3).1).collect();
    let (value, _) = dev.read_with_retry(3);
    println!("flaky bus (fails every 3rd): attempts per read {attempts:?}, value {value:?}");
    c.check("retry hides transient faults", attempts == [1, 1, 2, 1] && value == Ok(21_000));
    let mut ghost = Tmp102 { bus: FlakyBus { inner: Tmp102Model { raw12: 0 }, period: 100, count: 0 }, addr: 0x13 };
    let (r, n) = ghost.read_with_retry(3);
    println!("wrong address: {r:?} after {n} attempt(s) — NACK is not retried");
    c.check("NACK not retried", r == Err(BusError::Nack) && n == 1);

    // Pull-up sizing: rise time 30 % -> 70 % of an RC charge is RC ln(7/3).
    let k = (0.7f64 / 0.3).ln();
    for (mode, tr_ns) in [("standard 100 kHz", 1000.0), ("fast 400 kHz", 300.0)] {
        let r_max = tr_ns * 1e-9 / (k * 200e-12);
        println!("I2C {mode}: t_r <= {tr_ns} ns, Cb = 200 pF -> R_pullup <= {r_max:.0} Ω");
    }
    c.check("rise-time constant ln(7/3)", (k - 0.8473).abs() < 1e-4);
}

// ===========================================================================
// CHAPTER 14 — SCHEDULING: RMA, RESPONSE-TIME ANALYSIS, TIME ARITHMETIC
// ===========================================================================

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// Response-time analysis (fixed priorities, index 0 highest):
/// R = C_i + Σ_{j<i} ceil(R / T_j) C_j, iterated to a fixed point.
fn response_times(tasks: &[(u32, u32)]) -> Vec<Option<u32>> {
    tasks
        .iter()
        .enumerate()
        .map(|(i, &(ci, ti))| {
            let mut r = ci;
            loop {
                let next = ci + tasks[..i].iter().map(|&(cj, tj)| r.div_ceil(tj) * cj).sum::<u32>();
                if next > ti {
                    return None;
                }
                if next == r {
                    return Some(r);
                }
                r = next;
            }
        })
        .collect()
}

/// Unit-step simulation of preemptive fixed-priority scheduling, all tasks
/// released together at t = 0 (the critical instant). Returns worst
/// observed response time per task.
fn simulate_fixed_priority(tasks: &[(u32, u32)], horizon: u32) -> Vec<u32> {
    let mut remaining = vec![0u32; tasks.len()];
    let mut released = vec![0u32; tasks.len()];
    let mut worst = vec![0u32; tasks.len()];
    for t in 0..horizon {
        for (i, &(c, p)) in tasks.iter().enumerate() {
            if t % p == 0 {
                remaining[i] = c;
                released[i] = t;
            }
        }
        if let Some(i) = remaining.iter().position(|&r| r > 0) {
            remaining[i] -= 1;
            if remaining[i] == 0 {
                worst[i] = worst[i].max(t + 1 - released[i]);
            }
        }
    }
    worst
}

fn due_naive(now: u32, next: u32) -> bool {
    now >= next
}

/// Wrap-safe: interpret the difference as signed (valid while the two
/// times are less than 2^31 ticks apart).
fn due_wrapsafe(now: u32, next: u32) -> bool {
    now.wrapping_sub(next) as i32 >= 0
}

fn ch14(c: &mut Checker) {
    chapter("14. Scheduling: RMA bound, response-time analysis, tick arithmetic");

    let periods = [2u32, 5, 6];
    let hyper = periods.iter().fold(1, |l, &p| l / gcd(l, p) * p);
    println!("course task periods {periods:?}: hyperperiod = {hyper} ticks");
    c.check("lcm(2,5,6) = 30", hyper == 30);

    let bounds: Vec<String> = (1..=4).map(|n| format!("n={n}: {:.4}", n as f64 * (2f64.powf(1.0 / n as f64) - 1.0))).collect();
    println!("Liu-Layland bound n(2^(1/n)-1): {}; limit ln 2 = {:.4}", bounds.join(", "), 2f64.ln());

    let tasks = [(1u32, 4u32), (2, 6), (3, 12)];
    let u: f64 = tasks.iter().map(|&(c, t)| c as f64 / t as f64).sum();
    let rta = response_times(&tasks);
    let sim = simulate_fixed_priority(&tasks, 12);
    println!("tasks (C,T) {tasks:?}: U = {u:.4} > 0.7798, RTA = {rta:?}, simulated worst = {sim:?}");
    c.check("RTA proves the set schedulable despite U > bound", rta.iter().all(|r| r.is_some()));
    c.check("RTA equals critical-instant simulation", rta.iter().zip(&sim).all(|(r, s)| *r == Some(*s)));
    let full = [(1u32, 4u32), (2, 6), (5, 12)];
    let over = [(1u32, 4u32), (2, 6), (6, 12)];
    println!("tasks {full:?} (U = 1.0): RTA = {:?}", response_times(&full));
    println!("tasks {over:?} (U > 1): RTA = {:?}", response_times(&over));
    c.check("U = 1.0 set meets its deadline exactly", response_times(&full)[2] == Some(12));
    c.check("overloaded set detected", response_times(&over)[2].is_none());

    // Tick wrap: start 10 ticks before u32 overflow, period 4, 20 ticks.
    let start = u32::MAX - 9;
    let (mut fired_naive, mut fired_safe) = (vec![], vec![]);
    let (mut next_naive, mut next_safe) = (start, start);
    for k in 0..20u32 {
        let now = start.wrapping_add(k);
        if due_naive(now, next_naive) {
            fired_naive.push(k);
            next_naive = next_naive.wrapping_add(4);
        }
        if due_wrapsafe(now, next_safe) {
            fired_safe.push(k);
            next_safe = next_safe.wrapping_add(4);
        }
    }
    println!("ticks since u32::MAX-9 at which a period-4 task fired: naive `now >= next` {fired_naive:?}, wrap-safe {fired_safe:?}");
    c.check("wrap-safe comparison fires every 4 ticks", fired_safe == [0, 4, 8, 12, 16]);
    c.check("naive comparison misfires at the wrap", fired_naive != fired_safe);

    // Drift: the loop observes time late (jitter); compare rescheduling rules.
    let mut rng = Rng(14);
    let (mut next_a, mut next_b, mut runs_a, mut runs_b) = (0u32, 0u32, 0, 0);
    let mut now = 0u32;
    while now < 100_000 {
        if now >= next_a {
            runs_a += 1;
            next_a += 10; // drift-free
        }
        if now >= next_b {
            runs_b += 1;
            next_b = now + 10; // accumulates lateness
        }
        now += 1 + if rng.below(10) == 0 { 3 } else { 0 };
    }
    println!("100000 ticks, period 10, jittery loop: `next += period` ran {runs_a}x, `next = now + period` ran {runs_b}x");
    c.check("drift-free rule keeps the long-run rate", runs_a == 10_000);
    c.check("now+period rule drifts", runs_b < runs_a * 97 / 100);
}

// ===========================================================================
// CHAPTER 15 — CAPSTONE: CONTROLLERS ON A THERMAL PLANT
// ===========================================================================

trait Controller {
    fn name(&self) -> &'static str;
    /// Heater command in [0, 1].
    fn update(&mut self, setpoint: f64, measured: f64) -> f64;
    /// True for controllers that command a proportional actuator (no relay).
    fn continuous(&self) -> bool {
        false
    }
}

/// The capstone's controller: on below setpoint, off at or above.
struct BangBang;

/// On below setpoint - h, off above setpoint + h, otherwise hold.
struct Hysteresis {
    h: f64,
    on: bool,
}

/// PI with clamping anti-windup (integrate only while not saturated).
struct Pi {
    kp: f64,
    ki: f64,
    integ: f64,
}

impl Controller for BangBang {
    fn name(&self) -> &'static str {
        "bang-bang"
    }
    fn update(&mut self, sp: f64, y: f64) -> f64 {
        if y < sp {
            1.0
        } else {
            0.0
        }
    }
}

impl Controller for Hysteresis {
    fn name(&self) -> &'static str {
        "hysteresis ±0.25"
    }
    fn update(&mut self, sp: f64, y: f64) -> f64 {
        if y < sp - self.h {
            self.on = true;
        } else if y > sp + self.h {
            self.on = false;
        }
        if self.on {
            1.0
        } else {
            0.0
        }
    }
}

impl Controller for Pi {
    fn name(&self) -> &'static str {
        "PI (continuous)"
    }
    fn continuous(&self) -> bool {
        true
    }
    fn update(&mut self, sp: f64, y: f64) -> f64 {
        let e = sp - y;
        let u = self.kp * e + self.integ;
        if (0.0..=1.0).contains(&u) {
            self.integ += self.ki * e;
        }
        u.clamp(0.0, 1.0)
    }
}

struct ControlStats {
    rms: f64,
    peak_to_peak: f64,
    edges: u32,
}

/// First-order thermal plant dT/dt = (T_amb - T)/tau + G u, exact ZOH
/// discretization at 1 s; the sensor quantizes to 0.0625 °C and lags 2 s.
fn run_plant(ctrl: &mut dyn Controller) -> ControlStats {
    let (tau, g, t_amb, sp) = (600.0f64, 0.02, 12.0, 21.0);
    let decay = (-1.0 / tau).exp();
    let mut t: f64 = 18.0;
    let mut delay = [t; 2];
    let (mut sum2, mut n, mut lo, mut hi, mut edges, mut prev_u) = (0.0, 0, f64::MAX, f64::MIN, 0, 0.0);
    for k in 0..14_400 {
        let measured = (delay[0] / 0.0625).floor() * 0.0625;
        let u = ctrl.update(sp, measured);
        let t_inf = t_amb + g * tau * u;
        t = t_inf + (t - t_inf) * decay;
        delay = [delay[1], t];
        if k >= 7_200 {
            sum2 += (t - sp) * (t - sp);
            n += 1;
            lo = lo.min(t);
            hi = hi.max(t);
            if (u > 0.5) != (prev_u > 0.5) {
                edges += 1;
            }
        }
        prev_u = u;
    }
    ControlStats { rms: (sum2 / n as f64).sqrt(), peak_to_peak: hi - lo, edges }
}

fn ch15(c: &mut Checker) {
    chapter("15. Capstone: bang-bang, hysteresis and PI on a thermal plant");

    let mut controllers: [Box<dyn Controller>; 3] = [
        Box::new(BangBang),
        Box::new(Hysteresis { h: 0.25, on: false }),
        Box::new(Pi { kp: 0.5, ki: 0.002, integ: 0.0 }),
    ];
    println!("plant: tau 600 s, heater +0.02 °C/s, ambient 12 °C, setpoint 21 °C; last 2 h of 4 h:");
    println!("  {:<18} {:>11} {:>11} {:>12}", "controller", "RMS err", "peak-peak", "relay edges");
    let mut stats = vec![];
    for ctl in controllers.iter_mut() {
        let s = run_plant(ctl.as_mut());
        let edges = if ctl.continuous() { "n/a".to_string() } else { s.edges.to_string() };
        println!("  {:<18} {:>8.2e} °C {:>8.2e} °C {:>12}", ctl.name(), s.rms, s.peak_to_peak, edges);
        stats.push(s);
    }
    // Hysteresis cycle period: rise 2h at r_up, fall 2h at r_down.
    let r_down = (21.0 - 12.0) / 600.0;
    let r_up = 0.02 - r_down;
    let predicted = 0.5 / r_up + 0.5 / r_down;
    let measured = 2.0 * 7200.0 / stats[1].edges as f64;
    println!(
        "hysteresis: r_up = {r_up:.4} °C/s, r_down = {r_down:.4} °C/s; predicted period >= {predicted:.0} s, measured {measured:.0} s"
    );
    c.check("hysteresis trades ripple for fewer relay edges", stats[1].edges < stats[0].edges / 2);
    c.check("hysteresis period at least the dead-time-free estimate", measured >= predicted);
    c.check("PI has the smallest RMS error", stats[2].rms < stats[0].rms && stats[2].rms < stats[1].rms);
}

// ===========================================================================
// MAIN
// ===========================================================================

fn main() {
    println!("THEORY.md worked examples — every result below is asserted");
    let mut c = Checker::new();
    ch1(&mut c);
    ch2(&mut c);
    ch3(&mut c);
    ch4(&mut c);
    ch5(&mut c);
    ch6(&mut c);
    ch7(&mut c);
    ch8(&mut c);
    ch9(&mut c);
    ch10(&mut c);
    ch11(&mut c);
    ch12(&mut c);
    ch13(&mut c);
    ch14(&mut c);
    ch15(&mut c);
    println!("\n{} checks passed, {} failed", c.passed, c.failed);
    if c.failed > 0 {
        std::process::exit(1);
    }
}
