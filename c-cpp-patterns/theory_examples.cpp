/*
 * ============================================================================
 *  theory_examples.cpp — the worked examples of THEORY.md, self-checking
 * ============================================================================
 *
 *  Every chapter of THEORY.md quotes output from this program. Each example
 *  asserts its own results through EXPECT; the process exits nonzero if any
 *  expectation fails. `make theory` builds it twice, at -O2 and under
 *  AddressSanitizer + UBSanitizer, and runs both.
 *
 *  Reusable interfaces (each with several implementations behind it):
 *    Ch. 1  AssignStrategy  — Naive / ElementWise / CopyAndSwap / MoveSwap,
 *                             classified by one exception-safety harness
 *    Ch. 2  ErrorStrategy   — error codes / std::expected / exceptions
 *    Ch. 9  Shape           — the LSP contract checked against a hierarchy
 *    Ch. 11 Counter         — load+store / fetch_add / CAS loop / mutex
 *    Ch. 12 Clock           — steady clock / fake clock behind one policy
 *
 *  Usage: theory_examples [theory_ub.s theory_ub_dialect.s]
 *  The two optional assembly files (produced by `make theory`) feed the
 *  Chapter 6 optimizer checks; without them those checks are skipped.
 *
 *  Requires C++23 (std::expected). Linux/ELF for the Chapter 2 section
 *  sizes (skipped elsewhere).
 * ============================================================================
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <expected>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__linux__)
#include <elf.h>
#endif

#if defined(__SANITIZE_ADDRESS__)
constexpr bool kSanitized = true; // timing ratios are not asserted under ASan
#else
constexpr bool kSanitized = false;
#endif

/* ===========================================================================
 * Harness. EXPECT is a macro on purpose: it needs the *source text* of the
 * condition (#cond) and the line number — the text-manipulation job that
 * Chapter 8 says still belongs to the preprocessor.
 * ===========================================================================
 */
namespace harness {
int g_checks = 0;
int g_failures = 0;

void expect(bool ok, const char* text, int line)
{
    ++g_checks;
    if (!ok) {
        ++g_failures;
        std::cout << "    FAIL (line " << line << "): " << text << "\n";
    }
}

void section(const std::string& title)
{
    std::cout << "\n== " << title << " ==\n";
}

/* Prevent the optimizer from deleting a computed value (Chapter 6's as-if
 * rule would otherwise erase a benchmark whose result is unused). */
template <typename T>
void keep(T const& value)
{
    asm volatile("" : : "r,m"(value) : "memory");
}

/* Best-of-`reps` wall time of f(), in nanoseconds per `ops`. */
template <typename F>
double ns_per_op(F&& f, long ops, int reps = 5)
{
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        f();
        auto t1 = std::chrono::steady_clock::now();
        double ns = std::chrono::duration<double, std::nano>(t1 - t0).count();
        best = std::min(best, ns / static_cast<double>(ops));
    }
    return best;
}
} // namespace harness

#define EXPECT(cond) harness::expect(static_cast<bool>(cond), #cond, __LINE__)

static std::string fixed(double x, int digits)
{
    std::ostringstream os;
    os << std::fixed << std::setprecision(digits) << x;
    return os.str();
}

/* ===========================================================================
 * CHAPTER 1 — RAII and the exception-safety guarantees
 * ===========================================================================
 * A fault injector makes the k-th copy throw. The harness runs an operation
 * once per k = 0, 1, 2, ... until it completes without a throw, and after
 * every injected failure classifies the object's state:
 *   invariant broken            -> no guarantee
 *   invariant holds, changed    -> basic
 *   unchanged                   -> strong
 *   never threw at all          -> nothrow
 * This is the Abrahams/Sutter "exception-neutral testing" technique.
 */
namespace ch1 {

struct FaultInjector {
    static inline long countdown = -1; // -1 = disarmed
    static void tick()
    {
        if (countdown >= 0 && countdown-- == 0) throw std::runtime_error("injected");
    }
};

/* A value type whose COPY can fail (think: copying allocates). Moves cannot. */
struct Item {
    int v = 0;
    Item() = default;
    explicit Item(int x) : v(x) {}
    Item(const Item& o) : v(o.v) { FaultInjector::tick(); }
    Item& operator=(const Item& o)
    {
        FaultInjector::tick();
        v = o.v;
        return *this;
    }
    Item(Item&&) noexcept = default;
    Item& operator=(Item&&) noexcept = default;
    bool operator==(const Item&) const = default;
};

/* The object under test. INVARIANT: total == sum of items[i].v. */
struct Ledger {
    std::vector<Item> items;
    long total = 0;
    bool invariant_holds() const
    {
        long s = 0;
        for (const auto& it : items) s += it.v;
        return s == total;
    }
    bool operator==(const Ledger&) const = default;
};

/* One interface, four implementations of "replace the contents". */
class AssignStrategy {
public:
    virtual ~AssignStrategy() = default;
    virtual const char* name() const = 0;
    virtual void assign(Ledger& dst, const std::vector<Item>& src) const = 0;
    /* Called by the harness with the injector DISARMED, before assign(). */
    virtual void prepare(const std::vector<Item>& /*src*/) const {}
};

/* Assign element-wise, recompute the cache at the end. A throw midway
 * leaves new items with the OLD total: the invariant is broken. */
class NaiveAssign final : public AssignStrategy {
public:
    const char* name() const override { return "naive element-wise"; }
    void assign(Ledger& d, const std::vector<Item>& src) const override
    {
        for (std::size_t i = 0; i < src.size(); ++i) d.items[i] = src[i];
        d.total = 0;
        for (const auto& it : d.items) d.total += it.v;
    }
};

/* Same element-wise loop, but the cache is updated after each successful
 * step: every intermediate state satisfies the invariant. */
class ElementWiseAssign final : public AssignStrategy {
public:
    const char* name() const override { return "element-wise, cache kept"; }
    void assign(Ledger& d, const std::vector<Item>& src) const override
    {
        for (std::size_t i = 0; i < src.size(); ++i) {
            int old = d.items[i].v;
            d.items[i] = src[i];        // may throw
            d.total += d.items[i].v - old; // nothrow
        }
    }
};

/* Copy-and-swap: do all throwing work on a temporary, then commit with
 * nothrow operations only. */
class CopyAndSwapAssign final : public AssignStrategy {
public:
    const char* name() const override { return "copy-and-swap"; }
    void assign(Ledger& d, const std::vector<Item>& src) const override
    {
        std::vector<Item> tmp(src); // may throw; d untouched
        long t = 0;
        for (const auto& it : tmp) t += it.v;
        d.items.swap(tmp);          // nothrow
        d.total = t;                // nothrow
    }
};

/* When the caller can donate its vector, no copy happens at all. */
class MoveSwapAssign final : public AssignStrategy {
public:
    const char* name() const override { return "move-in (caller donates)"; }
    void assign(Ledger& d, const std::vector<Item>& src) const override
    {
        (void)src; // the donated copy was built by prepare(), outside the
                   // injected region: this is "the caller passed an rvalue"
        d.items.swap(donated_);
        long t = 0;
        for (const auto& it : d.items) t += it.v;
        d.total = t;
    }
    void prepare(const std::vector<Item>& src) const override { donated_ = src; }

private:
    mutable std::vector<Item> donated_;
};

enum class Guarantee { None, Basic, Strong, Nothrow };

const char* guarantee_name(Guarantee g)
{
    switch (g) {
    case Guarantee::None:    return "NONE (invariant broken)";
    case Guarantee::Basic:   return "basic";
    case Guarantee::Strong:  return "strong";
    case Guarantee::Nothrow: return "nothrow";
    }
    return "?";
}

struct Classification {
    Guarantee g;
    long injection_points;
};

Classification classify(const AssignStrategy& s)
{
    const std::vector<Item> src{ Item(10), Item(20), Item(30), Item(40) };
    Guarantee worst = Guarantee::Strong;
    long k = 0;
    for (;; ++k) {
        Ledger d;
        d.items = { Item(1), Item(2), Item(3), Item(4) };
        d.total = 10;
        const Ledger before = d; // copied while disarmed
        s.prepare(src);
        FaultInjector::countdown = k;
        bool threw = false;
        try {
            s.assign(d, src);
        } catch (const std::runtime_error&) {
            threw = true;
        }
        FaultInjector::countdown = -1;
        if (!threw) break; // k exceeded the number of copies: done
        Guarantee here = !d.invariant_holds() ? Guarantee::None
                       : (d == before)        ? Guarantee::Strong
                                              : Guarantee::Basic;
        worst = std::min(worst, here);
    }
    if (k == 0) worst = Guarantee::Nothrow;
    return { worst, k };
}

/* RAII under exceptions: the k-th acquisition throws; count leaks. */
int g_open = 0;
struct Handle {
    explicit Handle(long id)
    {
        FaultInjector::tick();
        (void)id;
        ++g_open;
    }
    ~Handle() { --g_open; }
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
};

void acquire_three()
{
    Handle a(1), b(2), c(3);
}

void run()
{
    harness::section("Chapter 1: exception-safety guarantees by fault injection");
    const NaiveAssign naive;
    const ElementWiseAssign elementwise;
    const CopyAndSwapAssign cas;
    const MoveSwapAssign mv;
    const AssignStrategy* all[] = { &naive, &elementwise, &cas, &mv };
    std::map<std::string, Guarantee> got;
    for (const AssignStrategy* s : all) {
        Classification c = classify(*s);
        got[s->name()] = c.g;
        std::cout << "    " << std::left << std::setw(26) << s->name()
                  << " injection points " << c.injection_points
                  << "  -> " << guarantee_name(c.g) << "\n";
    }
    EXPECT(got["naive element-wise"] == Guarantee::None);
    EXPECT(got["element-wise, cache kept"] == Guarantee::Basic);
    EXPECT(got["copy-and-swap"] == Guarantee::Strong);
    EXPECT(got["move-in (caller donates)"] == Guarantee::Nothrow);

    int leaks_total = 0;
    for (long k = 0; k < 3; ++k) {
        FaultInjector::countdown = k;
        try {
            acquire_three();
        } catch (const std::runtime_error&) {
        }
        FaultInjector::countdown = -1;
        leaks_total += g_open;
    }
    std::cout << "    RAII: throw at acquisition 0,1,2 -> leaked handles total = "
              << leaks_total << "\n";
    EXPECT(leaks_total == 0);
}
} // namespace ch1

/* ===========================================================================
 * CHAPTER 2 — error-handling cost models
 * ===========================================================================
 * One parse task, three error channels behind one interface. We measure
 * the happy path and the error path, and read this very binary's ELF
 * section headers to see the unwind tables that "zero-cost" EH stores.
 */
namespace ch2 {

enum class ParseErr { Empty = 1, NotDigit, Range };

/* The shared core: no error policy of its own. */
inline bool parse_core(std::string_view s, int& out, ParseErr& err) noexcept
{
    if (s.empty()) { err = ParseErr::Empty; return false; }
    long v = 0;
    for (char c : s) {
        if (c < '0' || c > '9') { err = ParseErr::NotDigit; return false; }
        v = v * 10 + (c - '0');
        if (v > 65535) { err = ParseErr::Range; return false; }
    }
    if (v < 1) { err = ParseErr::Range; return false; }
    out = static_cast<int>(v);
    return true;
}

[[gnu::noinline]] int parse_code(std::string_view s, int* out) noexcept
{
    ParseErr e{};
    int v = 0;
    if (!parse_core(s, v, e)) return static_cast<int>(e);
    *out = v;
    return 0;
}

/* What the Itanium ABI checks to decide "return in registers": size, and
 * trivial copy/move construction and destruction. (Copy ASSIGNMENT is not
 * trivial in libstdc++'s expected, and does not matter for returns.) */
static_assert(sizeof(std::expected<int, ParseErr>) == 8);
static_assert(std::is_trivially_copy_constructible_v<std::expected<int, ParseErr>>);
static_assert(std::is_trivially_move_constructible_v<std::expected<int, ParseErr>>);
static_assert(std::is_trivially_destructible_v<std::expected<int, ParseErr>>);

[[gnu::noinline]] std::expected<int, ParseErr> parse_expected(std::string_view s) noexcept
{
    ParseErr e{};
    int v = 0;
    if (!parse_core(s, v, e)) return std::unexpected(e);
    return v;
}

struct ParseError : std::runtime_error {
    ParseErr code;
    explicit ParseError(ParseErr c) : std::runtime_error("parse"), code(c) {}
};

[[gnu::noinline]] int parse_throwing(std::string_view s)
{
    ParseErr e{};
    int v = 0;
    if (!parse_core(s, v, e)) throw ParseError(e);
    return v;
}

struct Tally {
    long sum = 0;
    long errors = 0;
    bool operator==(const Tally&) const = default;
};

class ErrorStrategy {
public:
    virtual ~ErrorStrategy() = default;
    virtual const char* name() const = 0;
    virtual Tally run(const std::vector<std::string>& in) const = 0;
};

class CodeStrategy final : public ErrorStrategy {
public:
    const char* name() const override { return "error code + out-param"; }
    Tally run(const std::vector<std::string>& in) const override
    {
        Tally t;
        for (const auto& s : in) {
            int v = 0;
            if (parse_code(s, &v) != 0) { ++t.errors; continue; }
            t.sum += v;
        }
        return t;
    }
};

class ExpectedStrategy final : public ErrorStrategy {
public:
    const char* name() const override { return "std::expected"; }
    Tally run(const std::vector<std::string>& in) const override
    {
        Tally t;
        for (const auto& s : in) {
            auto r = parse_expected(s);
            if (!r) { ++t.errors; continue; }
            t.sum += *r;
        }
        return t;
    }
};

class ExceptionStrategy final : public ErrorStrategy {
public:
    const char* name() const override { return "exceptions"; }
    Tally run(const std::vector<std::string>& in) const override
    {
        Tally t;
        for (const auto& s : in) {
            try {
                t.sum += parse_throwing(s);
            } catch (const ParseError&) {
                ++t.errors;
            }
        }
        return t;
    }
};

/* Section sizes of an ELF64 file — read with memcpy (Chapter 6's legal
 * type punning), never by casting the byte buffer to a header pointer. */
std::map<std::string, std::uint64_t> elf_section_sizes(const char* path)
{
    std::map<std::string, std::uint64_t> out;
#if defined(__linux__)
    std::ifstream f(path, std::ios::binary);
    std::vector<char> buf((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    if (buf.size() < sizeof(Elf64_Ehdr)) return out;
    Elf64_Ehdr eh;
    std::memcpy(&eh, buf.data(), sizeof eh);
    if (std::memcmp(eh.e_ident, ELFMAG, SELFMAG) != 0 || eh.e_ident[EI_CLASS] != ELFCLASS64) return out;
    auto shdr = [&](std::size_t i, Elf64_Shdr& sh) {
        std::size_t off = eh.e_shoff + i * eh.e_shentsize;
        if (off + sizeof sh > buf.size()) return false;
        std::memcpy(&sh, buf.data() + off, sizeof sh);
        return true;
    };
    Elf64_Shdr strtab;
    if (!shdr(eh.e_shstrndx, strtab)) return out;
    for (std::size_t i = 0; i < eh.e_shnum; ++i) {
        Elf64_Shdr sh;
        if (!shdr(i, sh) || strtab.sh_offset + sh.sh_name >= buf.size()) continue;
        out[std::string(buf.data() + strtab.sh_offset + sh.sh_name)] = sh.sh_size;
    }
#else
    (void)path;
#endif
    return out;
}

void run()
{
    harness::section("Chapter 2: error-handling cost models");
    std::vector<std::string> happy, failing;
    for (int i = 0; i < 1000; ++i) {
        happy.push_back(std::to_string(1 + (i * 37) % 65535));
        failing.push_back(i % 2 ? "80x0" : "99999");
    }
    const CodeStrategy code;
    const ExpectedStrategy expected;
    const ExceptionStrategy exceptions;
    const ErrorStrategy* all[] = { &code, &expected, &exceptions };

    const Tally ref_ok = code.run(happy);
    const Tally ref_bad = code.run(failing);
    EXPECT(ref_ok.errors == 0 && ref_bad.errors == 1000);

    std::map<std::string, double> ok_ns, bad_ns;
    std::cout << "    strategy                  happy ns/parse   error ns/parse\n";
    for (const ErrorStrategy* s : all) {
        EXPECT(s->run(happy) == ref_ok);
        EXPECT(s->run(failing) == ref_bad);
        double a = harness::ns_per_op([&] { harness::keep(s->run(happy).sum); }, 1000);
        double b = harness::ns_per_op([&] { harness::keep(s->run(failing).sum); }, 1000);
        ok_ns[s->name()] = a;
        bad_ns[s->name()] = b;
        std::cout << "    " << std::left << std::setw(26) << s->name() << std::right
                  << std::setw(10) << fixed(a, 1) << std::setw(17) << fixed(b, 1) << "\n";
    }
    double ratio = bad_ns["exceptions"] / bad_ns["std::expected"];
    std::cout << "    throw/catch error path costs " << fixed(ratio, 0)
              << "x the std::expected error path\n";
    EXPECT(ratio > 10.0); // robust even under sanitizers: unwinding is microseconds
    if (!kSanitized) {
        // Zero-cost EH: the happy path through a try block is not slower
        // than returning a status (generous bound for timer noise).
        EXPECT(ok_ns["exceptions"] < 2.0 * ok_ns["error code + out-param"]);
    }

    auto sizes = elf_section_sizes("/proc/self/exe");
    if (!sizes.empty()) {
        std::cout << "    this binary: .text " << sizes[".text"] << " B, .eh_frame "
                  << sizes[".eh_frame"] << " B, .gcc_except_table "
                  << sizes[".gcc_except_table"] << " B\n";
        EXPECT(sizes[".eh_frame"] > 0);
        EXPECT(sizes[".gcc_except_table"] > 0);
    }
}
} // namespace ch2

/* ===========================================================================
 * CHAPTER 3 — strong types as dimensional analysis
 * ===========================================================================
 * Quantity<L, M, T> carries SI exponents (length, mass, time) in the type.
 * Multiplication adds exponent vectors, addition requires equal ones: the
 * dimension group Z^3 is checked by the compiler at zero runtime cost.
 */
namespace ch3 {

template <int L, int M, int T>
struct Quantity {
    double v;
};

template <int L, int M, int T>
constexpr Quantity<L, M, T> operator+(Quantity<L, M, T> a, Quantity<L, M, T> b)
{
    return { a.v + b.v };
}

template <int L1, int M1, int T1, int L2, int M2, int T2>
constexpr Quantity<L1 + L2, M1 + M2, T1 + T2> operator*(Quantity<L1, M1, T1> a, Quantity<L2, M2, T2> b)
{
    return { a.v * b.v };
}

template <int L1, int M1, int T1, int L2, int M2, int T2>
constexpr Quantity<L1 - L2, M1 - M2, T1 - T2> operator/(Quantity<L1, M1, T1> a, Quantity<L2, M2, T2> b)
{
    return { a.v / b.v };
}

using Meters = Quantity<1, 0, 0>;
using Seconds = Quantity<0, 0, 1>;
using Kilograms = Quantity<0, 1, 0>;
using Newtons = Quantity<1, 1, -2>;
using NewtonSeconds = Quantity<1, 1, -1>;

template <typename A, typename B>
concept Addable = requires(A a, B b) { a + b; };

static_assert(Addable<Meters, Meters>);
static_assert(!Addable<Meters, Seconds>, "length + time must not compile");
static_assert(std::is_same_v<decltype(Newtons{} * Seconds{}), NewtonSeconds>);
static_assert(std::is_same_v<decltype(Kilograms{} * Meters{} / (Seconds{} * Seconds{})), Newtons>);
static_assert(sizeof(Newtons) == sizeof(double));
static_assert(std::is_trivially_copyable_v<Newtons>);

constexpr double kNewtonsPerPoundForce = 4.4482216152605; // exact by definition

/* The pound-force-second, as a factory that returns the SI quantity. */
constexpr NewtonSeconds pound_force_seconds(double x) { return { x * kNewtonsPerPoundForce }; }

void run()
{
    harness::section("Chapter 3: dimensions as types");
    const Newtons thrust{ 22.0 };
    const Seconds burn{ 5.0 };
    const NewtonSeconds impulse = thrust * burn;
    std::cout << "    22 N * 5 s = " << impulse.v << " N*s (type Quantity<1,1,-1>)\n";
    EXPECT(impulse.v == 110.0);

    // The orbiter bug: a ground-software value in lbf*s consumed as N*s.
    const double reported = 10.0;
    const NewtonSeconds actual = pound_force_seconds(reported);
    const NewtonSeconds assumed{ reported }; // what an untyped interface does
    const double factor = actual.v / assumed.v;
    std::cout << "    10 lbf*s read as 10 N*s: impulse underestimated by factor "
              << fixed(factor, 4) << "\n";
    EXPECT(std::fabs(factor - 4.4482) < 1e-4);
    std::cout << "    sizeof(Newtons) = " << sizeof(Newtons)
              << " = sizeof(double); mixing L and T is a static_assert above\n";
}
} // namespace ch3

/* ===========================================================================
 * CHAPTER 4 — globals: hidden inputs and magic statics
 * ===========================================================================
 */
namespace ch4 {

std::atomic<int> g_constructions{ 0 };

struct Registry {
    Registry()
    {
        ++g_constructions;
        // Widen the race window: if initialization were not guarded, other
        // threads would run the constructor too while this one sleeps.
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    int lookups = 0;
};

Registry& registry()
{
    static Registry r; // C++11 "magic static": __cxa_guard_acquire/release
    return r;
}

int g_scale = 2; // the hidden input
int scaled(int x) { return x * g_scale; }
int scaled_explicit(int x, int scale) { return x * scale; }

void run()
{
    harness::section("Chapter 4: hidden inputs and thread-safe magic statics");
    const int a = scaled(21);
    g_scale = 3; // "somewhere else"
    const int b = scaled(21);
    std::cout << "    scaled(21) = " << a << " then " << b
              << ": not a function of its argument\n";
    EXPECT(a != b);
    EXPECT(scaled_explicit(21, 2) == scaled_explicit(21, 2));
    g_scale = 2;

    std::vector<std::thread> pool;
    for (int t = 0; t < 8; ++t) pool.emplace_back([] { (void)registry(); });
    for (auto& th : pool) th.join();
    std::cout << "    8 threads raced to first use; constructions = "
              << g_constructions.load() << "\n";
    EXPECT(g_constructions.load() == 1);
}
} // namespace ch4

/* ===========================================================================
 * CHAPTER 5 — the strlcpy contract and Schlemiel the Painter
 * ===========================================================================
 */
namespace ch5 {

std::size_t bounded_copy(char* dst, std::size_t dst_size, const char* src)
{
    std::size_t src_len = std::strlen(src);
    if (dst_size != 0) {
        std::size_t n = std::min(src_len, dst_size - 1);
        std::memcpy(dst, src, n);
        dst[n] = '\0';
    }
    return src_len;
}

long g_bytes_scanned = 0;

std::size_t counting_strlen(const char* s)
{
    std::size_t n = 0;
    while (s[n] != '\0') ++n;
    g_bytes_scanned += static_cast<long>(n);
    return n;
}

/* strcat semantics: find the end every time. */
void schlemiel_append(char* buf, const char* piece)
{
    char* end = buf + counting_strlen(buf);
    std::memcpy(end, piece, std::strlen(piece) + 1);
}

/* Carry the end with you: what a (pointer, length) API does. */
char* tracked_append(char* end, const char* piece)
{
    std::size_t n = std::strlen(piece);
    std::memcpy(end, piece, n + 1);
    return end + n;
}

void run()
{
    harness::section("Chapter 5: bounded copy contract, quadratic strcat");
    // Exhaustive property test of the postconditions over small domains.
    const char* sources[] = { "", "a", "configuration", "exactly8", "1234567" };
    long cases = 0, violations = 0;
    for (const char* src : sources) {
        for (std::size_t cap = 0; cap <= 16; ++cap) {
            char dst[17];
            std::memset(dst, 'X', sizeof dst);
            std::size_t r = bounded_copy(dst, cap, src);
            ++cases;
            const std::size_t len = std::strlen(src);
            bool ok = (r == len);
            if (cap > 0) {
                const std::size_t n = std::min(len, cap - 1);
                ok = ok && dst[n] == '\0' && std::memcmp(dst, src, n) == 0;
                ok = ok && ((r >= cap) == (n < len)); // truncation detectable
            }
            ok = ok && std::all_of(dst + cap, dst + 17, [](char c) { return c == 'X'; });
            if (!ok) ++violations;
        }
    }
    std::cout << "    bounded_copy: " << cases << " (source, capacity) cases, "
              << violations << " postcondition violations\n";
    EXPECT(violations == 0);

    const int pieces = 1000;
    const char* piece = "abcdefgh"; // 8 bytes
    std::vector<char> buf(pieces * 8 + 1, '\0');
    g_bytes_scanned = 0;
    for (int i = 0; i < pieces; ++i) schlemiel_append(buf.data(), piece);
    const long schlemiel = g_bytes_scanned;
    const long predicted = 8L * pieces * (pieces - 1) / 2;
    std::vector<char> buf2(pieces * 8 + 1, '\0');
    char* end = buf2.data();
    for (int i = 0; i < pieces; ++i) end = tracked_append(end, piece);
    std::cout << "    1000 appends of 8 bytes: strcat-style rescans " << schlemiel
              << " bytes (8*n(n-1)/2 = " << predicted << "); tracked end rescans 0\n";
    EXPECT(schlemiel == predicted);
    EXPECT(std::strcmp(buf.data(), buf2.data()) == 0);
    EXPECT(end - buf2.data() == 8000);
}
} // namespace ch5

/* ===========================================================================
 * CHAPTER 6 — UB, the as-if rule, and what the optimizer actually did
 * ===========================================================================
 */
namespace ch6 {

/* Generic overflow pre-check for any signed integer type. */
template <typename T>
bool safe_add(T a, T b, T* out)
{
    static_assert(std::is_signed_v<T>);
    if (b > 0 && a > std::numeric_limits<T>::max() - b) return false;
    if (b < 0 && a < std::numeric_limits<T>::min() - b) return false;
    *out = static_cast<T>(a + b);
    return true;
}

/* Extract one function's body from GNU as output: lines after "name:" up
 * to the next global (non-dot) label. */
std::string asm_body(const std::string& text, const std::string& fn)
{
    std::istringstream in(text);
    std::string line, body;
    bool inside = false;
    while (std::getline(in, line)) {
        bool is_label = !line.empty() && line.back() == ':' && line[0] != '.' &&
                        line[0] != '\t' && line[0] != ' ';
        if (is_label) {
            if (inside) break;
            inside = (line == fn + ":");
            continue;
        }
        if (inside) body += line + "\n";
    }
    return body;
}

struct AsmExpectation {
    int dialect;            // 0 = theory_ub.s, 1 = theory_ub_dialect.s
    const char* function;
    const char* must;       // substring that must appear ("" = none)
    const char* must_not;   // substring that must not appear ("" = none)
    const char* meaning;
};

/* Table-driven (Chapter 7): one row per claim THEORY.md makes. */
const AsmExpectation kAsm[] = {
    { 0, "ub_signed_wrap_check", "xorl\t%eax, %eax", "cmp", "x+1<x folded to false" },
    { 0, "ub_unsigned_wrap_check", "cmp", "", "unsigned: real compare kept" },
    { 0, "ub_mul_div_signed", "", "sar", "(2x)/2 -> x" },
    { 0, "ub_mul_div_unsigned", "and", "", "unsigned: top bit masked" },
    { 0, "ub_null_after_deref", "", "test", "null check after *p deleted" },
    { 0, "ub_alias", "movl\t$1, %eax", "(%rdi), %eax", "int/float store: no reload" },
    { 0, "ub_alias_same_type", "(%rdi), %eax", "", "int/int store: reload kept" },
    { 0, "asif_heap", "$42", "call", "new/delete elided" },
    { 1, "ub_signed_wrap_check", "cmp", "", "-fwrapv: compare kept" },
    { 1, "ub_mul_div_signed", "sar", "", "-fwrapv: shift kept" },
    { 1, "ub_null_after_deref", "test", "", "-fno-delete-null-pointer-checks" },
    { 1, "ub_alias", "(%rdi), %eax", "", "-fno-strict-aliasing: reload" },
};

std::string slurp(const char* path)
{
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

void run(int argc, char** argv)
{
    harness::section("Chapter 6: UB and the as-if rule");
    // Exhaustive check of safe_add over the whole int8_t domain against
    // exact arithmetic in a wider type.
    long accepted = 0, refused = 0, wrong = 0;
    for (int a = -128; a <= 127; ++a) {
        for (int b = -128; b <= 127; ++b) {
            std::int8_t r = 0;
            const bool ok = safe_add<std::int8_t>(static_cast<std::int8_t>(a),
                                                  static_cast<std::int8_t>(b), &r);
            const int exact = a + b;
            const bool fits = exact >= -128 && exact <= 127;
            if (ok != fits || (ok && r != exact)) ++wrong;
            (ok ? accepted : refused) += 1;
        }
    }
    std::cout << "    safe_add<int8_t> over all 65536 pairs: " << accepted
              << " accepted, " << refused << " refused, " << wrong << " wrong\n";
    EXPECT(wrong == 0 && accepted == 49152 && refused == 16384);

    if (argc < 3) {
        std::cout << "    SKIP optimizer checks (run via `make theory` to pass the .s files)\n";
        return;
    }
    const std::string files[2] = { slurp(argv[1]), slurp(argv[2]) };
    EXPECT(!files[0].empty() && !files[1].empty());
    for (const auto& e : kAsm) {
        const std::string body = asm_body(files[e.dialect], e.function);
        const bool has = *e.must == '\0' || body.find(e.must) != std::string::npos;
        const bool hasnt = *e.must_not == '\0' || body.find(e.must_not) == std::string::npos;
        const bool ok = !body.empty() && has && hasnt;
        std::cout << "    [" << (ok ? "ok" : "!!") << "] " << (e.dialect ? "dialect " : "-O2     ")
                  << std::left << std::setw(24) << e.function << e.meaning << "\n";
        harness::expect(ok, e.meaning, __LINE__);
    }
}
} // namespace ch6

/* ===========================================================================
 * CHAPTER 7 — equivalence by exhaustion; tables with checked invariants
 * ===========================================================================
 */
namespace ch7 {

const char* validate_arrow(bool items, bool stock, bool paid, bool addr)
{
    if (items) {
        if (stock) {
            if (paid) {
                if (addr) return "accepted";
                else return "bad address";
            } else return "unpaid";
        } else return "out of stock";
    } else return "empty order";
}

const char* validate_guards(bool items, bool stock, bool paid, bool addr)
{
    if (!items) return "empty order";
    if (!stock) return "out of stock";
    if (!paid) return "unpaid";
    if (!addr) return "bad address";
    return "accepted";
}

struct Row {
    int code;
    const char* meaning;
};

constexpr std::array<Row, 5> kTable{ { { 200, "OK" },
                                       { 301, "Moved Permanently" },
                                       { 404, "Not Found" },
                                       { 418, "I'm a teapot" },
                                       { 503, "Service Unavailable" } } };

/* The table's invariant (sorted, unique) is proven at compile time, which
 * is what licenses the binary search below. */
constexpr bool strictly_sorted(const std::array<Row, 5>& t)
{
    for (std::size_t i = 1; i < t.size(); ++i)
        if (!(t[i - 1].code < t[i].code)) return false;
    return true;
}
static_assert(strictly_sorted(kTable));

const char* lookup(int code)
{
    auto it = std::lower_bound(kTable.begin(), kTable.end(), code,
                               [](const Row& r, int c) { return r.code < c; });
    return (it != kTable.end() && it->code == code) ? it->meaning : "Unknown";
}

void run()
{
    harness::section("Chapter 7: arrow vs guards, proven equal by exhaustion");
    int agree = 0;
    std::map<std::string, int> outcomes;
    for (int m = 0; m < 16; ++m) {
        bool a = m & 1, b = m & 2, c = m & 4, d = m & 8;
        const char* x = validate_arrow(a, b, c, d);
        const char* y = validate_guards(a, b, c, d);
        if (std::strcmp(x, y) == 0) ++agree;
        ++outcomes[x];
    }
    std::cout << "    16/16 inputs agree: " << (agree == 16 ? "yes" : "NO")
              << "; outcome multiplicities:";
    for (const auto& [k, v] : outcomes) std::cout << " " << k << "=" << v;
    std::cout << "\n";
    EXPECT(agree == 16);
    EXPECT(outcomes["empty order"] == 8 && outcomes["accepted"] == 1);
    EXPECT(std::strcmp(lookup(418), "I'm a teapot") == 0);
    EXPECT(std::strcmp(lookup(999), "Unknown") == 0);
    std::cout << "    lookup(418) = \"" << lookup(418) << "\", lookup(999) = \""
              << lookup(999) << "\" (binary search, sortedness static_assert'ed)\n";
}
} // namespace ch7

/* ===========================================================================
 * CHAPTER 8 — the preprocessor: hygiene failures and the X-macro
 * ===========================================================================
 */
namespace ch8 {

#define SQUARE_BAD(x) x * x
#define SQUARE_OK(x) ((x) * (x))

constexpr int square(int x) { return x * x; }
consteval int must_be_compile_time(int x) { return square(x) + 1; }

#define PACKET_KINDS(X) \
    X(Handshake)        \
    X(Data)             \
    X(Ack)              \
    X(Goodbye)

enum class PacketKind {
#define AS_ENUM(name) name,
    PACKET_KINDS(AS_ENUM)
#undef AS_ENUM
};

constexpr std::string_view kPacketNames[] = {
#define AS_STRING(name) #name,
    PACKET_KINDS(AS_STRING)
#undef AS_STRING
};

constexpr int kPacketCount = 0
#define AS_ONE(name) +1
    PACKET_KINDS(AS_ONE)
#undef AS_ONE
    ;

static_assert(static_cast<std::size_t>(kPacketCount) == std::size(kPacketNames));
static_assert(kPacketNames[static_cast<int>(PacketKind::Ack)] == "Ack");
static_assert(must_be_compile_time(7) == 50);

int g_calls = 0;
int next_value() { return ++g_calls; }

void run()
{
    harness::section("Chapter 8: macro hygiene, constexpr, X-macros");
    const int bad = SQUARE_BAD(1 + 2);
    const int ok = SQUARE_OK(1 + 2);
    std::cout << "    SQUARE_BAD(1 + 2) = " << bad << " (expands to 1 + 2 * 1 + 2), SQUARE_OK = "
              << ok << ", square() = " << square(1 + 2) << "\n";
    EXPECT(bad == 5 && ok == 9);

    g_calls = 0;
    const int twice = SQUARE_OK(next_value()); // two calls: 1 * 2
    std::cout << "    SQUARE_OK(next_value()) evaluated the argument " << g_calls
              << " times, giving " << twice << " (not a square!)\n";
    EXPECT(g_calls == 2 && twice == 2);
    g_calls = 0;
    const int once = square(next_value());
    EXPECT(g_calls == 1 && once == 1);

    std::cout << "    X-macro: " << kPacketCount << " kinds, names and enum in lockstep"
                 " (static_assert)\n";
}
} // namespace ch8

/* ===========================================================================
 * CHAPTER 9 — Liskov substitution, checked; slicing, dissected
 * ===========================================================================
 */
namespace ch9 {

/* The mutable-rectangle contract, as an executable postcondition check:
 * after set_width(w), width()==w AND height() is unchanged. */
class MutableRect {
public:
    virtual ~MutableRect() = default;
    virtual void set_width(double w) { w_ = w; }
    virtual void set_height(double h) { h_ = h; }
    double width() const { return w_; }
    double height() const { return h_; }
    double area() const { return w_ * h_; }

protected:
    double w_ = 1, h_ = 1;
};

/* Square-is-a-rectangle, the textbook way. It must keep w == h, so its
 * setters STRENGTHEN the postcondition in an incompatible way. */
class MutableSquare final : public MutableRect {
public:
    void set_width(double w) override { w_ = h_ = w; }
    void set_height(double h) override { w_ = h_ = h; }
};

/* Client code written against the base contract. */
bool rect_contract_holds(MutableRect& r)
{
    r.set_width(2);
    r.set_height(5);
    r.set_width(3);
    return r.width() == 3 && r.height() == 5 && r.area() == 15;
}

/* The LSP-respecting design: an immutable, read-only interface. Square
 * and Rect are both values of it; no method exists whose postcondition a
 * Square would have to break. */
class Shape {
public:
    virtual ~Shape() = default;
    virtual double area() const = 0;
    virtual double perimeter() const = 0;
};

class Rect final : public Shape {
public:
    Rect(double w, double h) : w_(w), h_(h) {}
    double area() const override { return w_ * h_; }
    double perimeter() const override { return 2 * (w_ + h_); }
    Rect with_width(double w) const { return { w, h_ }; } // returns a NEW value

private:
    double w_, h_;
};

class Square final : public Shape {
public:
    explicit Square(double s) : s_(s) {}
    double area() const override { return s_ * s_; }
    double perimeter() const override { return 4 * s_; }

private:
    double s_;
};

/* A Shape-level property every subtype must satisfy. For any rectangle,
 * P^2 = 4(w+h)^2 >= 16wh = 16A (AM-GM), with equality iff it is a square. */
bool shape_contract_holds(const Shape& s)
{
    return s.area() > 0 && s.perimeter() * s.perimeter() >= 16 * s.area() - 1e-9;
}

/* Slicing anatomy. */
struct Base {
    int base_id = 0;
    virtual ~Base() = default;
    virtual std::string who() const { return "Base"; }
    Base() = default;
    Base(const Base&) = default;
    Base& operator=(const Base&) = default;
};

struct Derived : Base {
    int extra = 0;
    std::string who() const override { return "Derived"; }
};

/* The fix: a polymorphic base whose copy is protected, so `SafeBase b = d;`
 * does not compile; polymorphic copying goes through clone(). (Concrete,
 * not abstract, so the static_assert below tests the access rule and not
 * mere abstractness.) */
struct SafeBase {
    SafeBase() = default;
    virtual ~SafeBase() = default;
    virtual std::unique_ptr<SafeBase> clone() const { return std::unique_ptr<SafeBase>(new SafeBase(*this)); }
    virtual std::string who() const { return "SafeBase"; }

protected:
    SafeBase(const SafeBase&) = default; // only the hierarchy itself may copy
    SafeBase& operator=(const SafeBase&) = delete;
};

struct SafeDerived final : SafeBase {
    SafeDerived() = default;
    SafeDerived(const SafeDerived&) = default;
    std::unique_ptr<SafeBase> clone() const override { return std::make_unique<SafeDerived>(*this); }
    std::string who() const override { return "SafeDerived"; }
};

static_assert(!std::is_copy_constructible_v<SafeBase>, "slicing copy must not compile");

void run()
{
    harness::section("Chapter 9: LSP as a checked contract; slicing anatomy");
    MutableRect r;
    MutableSquare s;
    const bool rect_ok = rect_contract_holds(r);
    const bool square_ok = rect_contract_holds(s);
    std::cout << "    MutableRect contract (w=3,h=5 => area 15): rect " << (rect_ok ? "holds" : "BROKEN")
              << ", square " << (square_ok ? "holds" : "BROKEN") << " (area " << s.area() << ")\n";
    EXPECT(rect_ok && !square_ok);

    const Rect rr(3, 5);
    const Square sq(4);
    const Shape* shapes[] = { &rr, &sq };
    int passes = 0;
    for (const Shape* sh : shapes) passes += shape_contract_holds(*sh);
    std::cout << "    immutable Shape contract: " << passes << "/2 subtypes pass\n";
    EXPECT(passes == 2);
    EXPECT(rr.with_width(4).area() == 20);

    Derived d1, d2;
    d1.base_id = 1;
    d1.extra = 111;
    d2.base_id = 2;
    d2.extra = 222;
    Base sliced = d1; // copy slicing: Base copy ctor, vptr -> Base
    Base& ref = d1;
    ref = d2;         // assignment slicing: only Base::operator= runs
    std::cout << "    copy slice: who() = " << sliced.who() << "\n";
    std::cout << "    assign via Base&: d1 is now {base_id=" << d1.base_id << ", extra="
              << d1.extra << "} — a chimera of d2's base and d1's tail\n";
    EXPECT(sliced.who() == "Base");
    EXPECT(d1.base_id == 2 && d1.extra == 111);

    SafeDerived sd;
    const SafeBase& sb = sd;
    auto copy = sb.clone();
    std::cout << "    clone() through SafeBase&: who() = " << copy->who() << "\n";
    EXPECT(copy->who() == "SafeDerived");
}
} // namespace ch9

/* ===========================================================================
 * CHAPTER 10 — rule of 0/3/5, value semantics, move_if_noexcept
 * ===========================================================================
 */
namespace ch10 {

template <bool NoexceptMove>
struct Probe {
    static inline long copies = 0;
    static inline long moves = 0;
    static void reset() { copies = moves = 0; }
    Probe() = default;
    Probe(const Probe&) { ++copies; }
    Probe(Probe&&) noexcept(NoexceptMove) { ++moves; }
    Probe& operator=(const Probe&) { ++copies; return *this; }
    Probe& operator=(Probe&&) noexcept(NoexceptMove) { ++moves; return *this; }
};

/* Rule of zero: nothing declared, all six members implicit and correct. */
struct RuleOfZero {
    Probe<true> p;
};

/* A "harmless" empty destructor: it suppresses the implicit move
 * operations, so std::move silently COPIES. */
struct HasEmptyDtor {
    Probe<true> p;
    ~HasEmptyDtor() {}
};

static_assert(std::is_nothrow_move_constructible_v<RuleOfZero>);
static_assert(std::is_move_constructible_v<HasEmptyDtor>); // true — via the copy ctor!

struct GrowthStats {
    long reallocations = 0;
    long relocated = 0; // elements moved/copied by reallocations
};

template <typename T>
GrowthStats grow(std::vector<T>& v, long n)
{
    GrowthStats g;
    for (long i = 0; i < n; ++i) {
        if (v.size() == v.capacity() && !v.empty()) {
            ++g.reallocations;
            g.relocated += static_cast<long>(v.size());
        }
        v.emplace_back();
    }
    return g;
}

void run()
{
    harness::section("Chapter 10: special members, value semantics, noexcept");
    Probe<true>::reset();
    RuleOfZero z1;
    RuleOfZero z2 = std::move(z1);
    const long zero_moves = Probe<true>::moves, zero_copies = Probe<true>::copies;
    Probe<true>::reset();
    HasEmptyDtor e1;
    HasEmptyDtor e2 = std::move(e1);
    const long dtor_moves = Probe<true>::moves, dtor_copies = Probe<true>::copies;
    (void)z2;
    (void)e2;
    std::cout << "    std::move(RuleOfZero):   " << zero_copies << " copies, " << zero_moves << " moves\n";
    std::cout << "    std::move(HasEmptyDtor): " << dtor_copies << " copies, " << dtor_moves
              << " moves  (~T(){} suppressed the implicit move)\n";
    EXPECT(zero_moves == 1 && zero_copies == 0);
    EXPECT(dtor_moves == 0 && dtor_copies == 1);

    const long N = 1000;
    Probe<true>::reset();
    std::vector<Probe<true>> fast;
    const GrowthStats gf = grow(fast, N);
    const long fast_copies = Probe<true>::copies, fast_moves = Probe<true>::moves;
    Probe<false>::reset();
    std::vector<Probe<false>> slow;
    const GrowthStats gs = grow(slow, N);
    const long slow_copies = Probe<false>::copies, slow_moves = Probe<false>::moves;
    std::cout << "    " << N << " emplace_backs: " << gf.reallocations << " reallocations, "
              << gf.relocated << " elements relocated (bound 2N = " << 2 * N << ")\n";
    std::cout << "      noexcept move:  " << fast_copies << " copies, " << fast_moves << " moves\n";
    std::cout << "      throwing move:  " << slow_copies << " copies, " << slow_moves
              << " moves  (move_if_noexcept chose copy for the strong guarantee)\n";
    EXPECT(gf.relocated == gs.relocated && gf.relocated <= 2 * N);
    EXPECT(fast_copies == 0 && fast_moves == gf.relocated);
    EXPECT(slow_moves == 0 && slow_copies == gs.relocated);

    // Regular-type laws (Stepanov): copy => equal; copies are independent.
    std::vector<int> a{ 1, 2, 3 };
    std::vector<int> b = a;
    const bool equal_after_copy = (a == b);
    b.push_back(4);
    EXPECT(equal_after_copy && a.size() == 3 && a != b);

    // unique_ptr: move-only, the "no-cloning" ownership discipline.
    static_assert(!std::is_copy_constructible_v<std::unique_ptr<int>>);
    auto owner = std::make_unique<int>(7);
    auto next = std::move(owner);
    EXPECT(owner == nullptr && *next == 7);
}
} // namespace ch10

/* ===========================================================================
 * CHAPTER 11 — one Counter interface, four synchronization strategies
 * ===========================================================================
 */
namespace ch11 {

class Counter {
public:
    virtual ~Counter() = default;
    virtual const char* name() const = 0;
    virtual bool exact() const = 0; // linearizable increment?
    virtual void increment() = 0;
    virtual long value() const = 0;
};

class LoadStoreCounter final : public Counter {
public:
    const char* name() const override { return "load + store (RMW hole)"; }
    bool exact() const override { return false; }
    void increment() override { n_.store(n_.load() + 1); }
    long value() const override { return n_.load(); }

private:
    std::atomic<long> n_{ 0 };
};

class FetchAddCounter final : public Counter {
public:
    const char* name() const override { return "fetch_add"; }
    bool exact() const override { return true; }
    void increment() override { n_.fetch_add(1, std::memory_order_relaxed); }
    long value() const override { return n_.load(); }

private:
    std::atomic<long> n_{ 0 };
};

class CasCounter final : public Counter {
public:
    const char* name() const override { return "CAS retry loop"; }
    bool exact() const override { return true; }
    void increment() override
    {
        long seen = n_.load(std::memory_order_relaxed);
        while (!n_.compare_exchange_weak(seen, seen + 1, std::memory_order_relaxed)) {
            ++retries_; // `seen` was refreshed by the failed CAS
        }
    }
    long value() const override { return n_.load(); }
    long retries() const { return retries_.load(); }

private:
    std::atomic<long> n_{ 0 };
    std::atomic<long> retries_{ 0 };
};

class MutexCounter final : public Counter {
public:
    const char* name() const override { return "mutex + lock_guard"; }
    bool exact() const override { return true; }
    void increment() override
    {
        std::lock_guard<std::mutex> lock(m_);
        ++n_;
    }
    long value() const override
    {
        std::lock_guard<std::mutex> lock(m_);
        return n_;
    }

private:
    mutable std::mutex m_;
    long n_ = 0;
};

void run()
{
    harness::section("Chapter 11: lost updates and linearizable increments");
    const int threads = 4;
    const long per = 100000;
    LoadStoreCounter racy;
    FetchAddCounter fa;
    CasCounter cas;
    MutexCounter mx;
    Counter* all[] = { &racy, &fa, &cas, &mx };
    std::cout << "    " << threads << " threads x " << per << " increments (expected "
              << threads * per << ")\n";
    for (Counter* c : all) {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t)
            pool.emplace_back([c, per] {
                for (long i = 0; i < per; ++i) c->increment();
            });
        for (auto& th : pool) th.join();
        double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count();
        const long v = c->value();
        std::cout << "    " << std::left << std::setw(26) << c->name() << std::right << std::setw(8)
                  << v << "  lost " << std::setw(6) << threads * per - v << "  "
                  << fixed(ns / static_cast<double>(threads * per), 1) << " ns/inc\n";
        if (c->exact()) EXPECT(v == threads * per);
        else EXPECT(v <= threads * per && v > 0);
    }
    std::cout << "    CAS retries (contention made visible): " << cas.retries() << "\n";
}
} // namespace ch11

/* ===========================================================================
 * CHAPTER 12 — time as an injected dependency; amortized growth
 * ===========================================================================
 */
namespace ch12 {

class Clock {
public:
    virtual ~Clock() = default;
    virtual std::int64_t now_ms() const = 0;
};

class SteadyClock final : public Clock {
public:
    std::int64_t now_ms() const override
    {
        return std::chrono::duration_cast<std::chrono::milliseconds>(
                   std::chrono::steady_clock::now().time_since_epoch())
            .count();
    }
};

class FakeClock final : public Clock {
public:
    explicit FakeClock(std::int64_t t) : t_(t) {}
    std::int64_t now_ms() const override { return t_; }
    void advance(std::int64_t dt) { t_ += dt; }

private:
    std::int64_t t_;
};

class SessionPolicy {
public:
    static constexpr std::int64_t kTimeoutMs = 30 * 60 * 1000;
    explicit SessionPolicy(const Clock& clock) : clock_(clock), started_(clock.now_ms()) {}
    bool expired() const { return clock_.now_ms() - started_ > kTimeoutMs; }

private:
    const Clock& clock_;
    std::int64_t started_;
};

void run()
{
    harness::section("Chapter 12: injected clock; geometric growth");
    FakeClock clock(1'000'000);
    SessionPolicy session(clock);
    clock.advance(SessionPolicy::kTimeoutMs);
    const bool at_boundary = session.expired();
    clock.advance(1);
    const bool after = session.expired();
    std::cout << "    fake clock: expired at exactly 30:00.000? " << at_boundary
              << "   at 30:00.001? " << after << "\n";
    EXPECT(!at_boundary && after);
    SteadyClock real;
    SessionPolicy live(real);
    EXPECT(!live.expired()); // same class, production clock

    std::vector<int> v;
    std::vector<std::size_t> caps;
    for (int i = 0; i < 200000; ++i) {
        if (caps.empty() || v.capacity() != caps.back()) caps.push_back(v.capacity());
        v.push_back(i);
    }
    if (v.capacity() != caps.back()) caps.push_back(v.capacity());
    const long allocations = static_cast<long>(caps.size()) - 1; // caps[0] == 0
    std::cout << "    200000 push_backs: " << allocations << " allocations, final capacity "
              << v.capacity() << " = 2^" << std::log2(static_cast<double>(v.capacity()))
              << "; reserve() makes it 1\n";
    EXPECT(allocations == 1 + static_cast<long>(std::ceil(std::log2(200000.0))));
}
} // namespace ch12

/* ===========================================================================
 * MAIN — table-driven, like Chapter 7 recommends
 * ===========================================================================
 */
int main(int argc, char** argv)
{
    std::cout << "theory_examples — worked examples for THEORY.md"
              << (kSanitized ? " [ASan+UBSan build]" : "") << "\n";
    ch1::run();
    ch2::run();
    ch3::run();
    ch4::run();
    ch5::run();
    ch6::run(argc, argv);
    ch7::run();
    ch8::run();
    ch9::run();
    ch10::run();
    ch11::run();
    ch12::run();

    std::cout << "\n" << harness::g_checks - harness::g_failures << "/" << harness::g_checks
              << " checks passed\n";
    if (harness::g_failures != 0) {
        std::cout << "THEORY EXAMPLES FAILED\n";
        return EXIT_FAILURE;
    }
    std::cout << "ALL THEORY EXAMPLES PASSED\n";
    return EXIT_SUCCESS;
}
