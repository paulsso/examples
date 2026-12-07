/*
 * ============================================================================
 *  theory_examples.cpp — the worked examples of THEORY.md, self-checking
 * ============================================================================
 *
 *  One section per course chapter. Every example asserts its own results
 *  through EXPECT; the process exits nonzero if any expectation fails.
 *  `make theory` builds it at -O2 and under ASan+UBSan and runs both (the
 *  sanitized build shrinks the benchmarks and skips timing assertions).
 *
 *  Interfaces with several implementations behind them:
 *    Ch. 11  Integrator   — explicit Euler / semi-implicit Euler /
 *                           velocity Verlet / RK4, one stability harness
 *    Ch. 11  ConvexShape  — Polygon / Disc, one GJK routine for both
 *    Ch. 12  IRenderer    — framebuffer backend / counting decorator
 *    Ch. 13  heuristics   — Dijkstra / Manhattan / weighted A*, one search
 *
 *  Usage: theory_examples [theory_devirt.s]
 *  The optional assembly file feeds the Chapter 5 devirtualization checks.
 *  Requires C++20 (concepts). The Chapter 5 vtable peek assumes the
 *  Itanium C++ ABI (GCC/Clang on Linux/macOS).
 * ============================================================================
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <type_traits>
#include <typeindex>
#include <typeinfo>
#include <unordered_map>
#include <utility>
#include <vector>

#if defined(__SANITIZE_ADDRESS__)
constexpr bool kSanitized = true;
#else
constexpr bool kSanitized = false;
#endif

/* ===========================================================================
 * Harness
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

void section(const std::string& title) { std::cout << "\n== " << title << " ==\n"; }

template <typename T>
void keep(T const& value)
{
    asm volatile("" : : "r,m"(value) : "memory");
}

template <typename F>
double best_ms(F&& f, int reps = 3)
{
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        f();
        auto t1 = std::chrono::steady_clock::now();
        best = std::min(best, std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
    return best;
}
} // namespace harness

#define EXPECT(cond) harness::expect(static_cast<bool>(cond), #cond, __LINE__)

static std::string fx(double x, int digits)
{
    std::ostringstream os;
    os << std::fixed << std::setprecision(digits) << x;
    return os.str();
}

static std::string sci(double x, int digits = 2)
{
    std::ostringstream os;
    os << std::scientific << std::setprecision(digits) << x;
    return os.str();
}

/* A small double-precision 2D vector shared by several chapters. */
struct V2 {
    double x = 0, y = 0;
};
static V2 operator+(V2 a, V2 b) { return { a.x + b.x, a.y + b.y }; }
static V2 operator-(V2 a, V2 b) { return { a.x - b.x, a.y - b.y }; }
static V2 operator-(V2 a) { return { -a.x, -a.y }; }
static V2 operator*(V2 a, double s) { return { a.x * s, a.y * s }; }
static double dot(V2 a, V2 b) { return a.x * b.x + a.y * b.y; }
static double cross(V2 a, V2 b) { return a.x * b.y - a.y * b.x; }
static double len(V2 a) { return std::sqrt(dot(a, a)); }

/* ===========================================================================
 * CHAPTER 1 — overload resolution, references at the ABI level
 * ===========================================================================
 */
namespace ch1 {
struct IntTag {};
struct FloatTag {};
struct StrTag {};
IntTag pick(int);
FloatTag pick(float);
StrTag pick(const std::string&);

template <typename T>
concept Pickable = requires(T t) { pick(t); };

static_assert(std::is_same_v<decltype(pick('a')), IntTag>, "promotion beats conversion");
static_assert(std::is_same_v<decltype(pick(short{ 1 })), IntTag>);
static_assert(std::is_same_v<decltype(pick(2.5f)), FloatTag>);
static_assert(!Pickable<double>, "double->int and double->float tie: ambiguous");
static_assert(std::is_same_v<decltype(pick("goblin")), StrTag>, "user-defined conversion");

struct HoldsRef {
    int& r;
};
static_assert(sizeof(HoldsRef) == sizeof(int*), "a reference member is a pointer underneath");

void run()
{
    harness::section("Chapter 1: overload ranking and references");
    std::cout << "    pick('a') -> int (promotion); pick(2.5f) -> float (exact);\n"
                 "    pick(2.5) -> ambiguous (two conversions tie); all static_assert'ed\n"
              << "    sizeof(struct{int&}) = " << sizeof(HoldsRef) << " = sizeof(int*)\n";
    EXPECT(sizeof(HoldsRef) == 8 || sizeof(HoldsRef) == 4);
}
} // namespace ch1

/* ===========================================================================
 * CHAPTER 2 — construction/destruction order, partial construction
 * ===========================================================================
 */
namespace ch2 {
std::vector<std::string> g_log;

struct Res {
    std::string name;
    explicit Res(std::string n, bool fail = false) : name(std::move(n))
    {
        if (fail) throw std::runtime_error("ctor failed");
        g_log.push_back("+" + name);
    }
    ~Res() { g_log.push_back("-" + name); }
    Res(const Res&) = delete;
    Res& operator=(const Res&) = delete;
};

struct Sprite {
    Res texture{ "tex" };
    Res sound{ "snd" };
    Res shader;
    explicit Sprite(bool fail_shader) : shader("shd", fail_shader) {}
};

std::string joined()
{
    std::string s;
    for (const auto& e : g_log) s += e + " ";
    return s;
}

void run()
{
    harness::section("Chapter 2: member order and partial construction");
    g_log.clear();
    { Sprite ok(false); }
    const std::string full = joined();
    g_log.clear();
    try {
        Sprite bad(true);
    } catch (const std::runtime_error&) {
    }
    const std::string partial = joined();
    std::cout << "    full lifetime : " << full << "\n"
              << "    shader throws : " << partial << "(no -shd: it never existed)\n";
    EXPECT(full == "+tex +snd +shd -shd -snd -tex ");
    EXPECT(partial == "+tex +snd -snd -tex ");
}
} // namespace ch2

/* ===========================================================================
 * CHAPTER 3 — homogeneous coordinates, quaternions and SU(2)
 * ===========================================================================
 */
namespace ch3 {

struct Mat3 {
    double m[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };

    static Mat3 translation(V2 t)
    {
        Mat3 r;
        r.m[0][2] = t.x;
        r.m[1][2] = t.y;
        return r;
    }
    static Mat3 rotation(double a)
    {
        Mat3 r;
        r.m[0][0] = std::cos(a);
        r.m[0][1] = -std::sin(a);
        r.m[1][0] = std::sin(a);
        r.m[1][1] = std::cos(a);
        return r;
    }
    Mat3 operator*(const Mat3& o) const
    {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                r.m[i][j] = 0;
                for (int k = 0; k < 3; ++k) r.m[i][j] += m[i][k] * o.m[k][j];
            }
        return r;
    }
    /* w = 1: a point (translation applies); w = 0: a direction (it does not). */
    V2 apply(V2 p, double w) const
    {
        return { m[0][0] * p.x + m[0][1] * p.y + m[0][2] * w,
                 m[1][0] * p.x + m[1][1] * p.y + m[1][2] * w };
    }
    double max_abs_diff(const Mat3& o) const
    {
        double d = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) d = std::max(d, std::fabs(m[i][j] - o.m[i][j]));
        return d;
    }
};

/* Inverse of a rigid transform [R t; 0 1] is [R^T  -R^T t; 0 1]: no general
 * 3x3 inversion needed, because R is orthogonal. */
Mat3 rigid_inverse(const Mat3& a)
{
    Mat3 r;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) r.m[i][j] = a.m[j][i];
    r.m[0][2] = -(r.m[0][0] * a.m[0][2] + r.m[0][1] * a.m[1][2]);
    r.m[1][2] = -(r.m[1][0] * a.m[0][2] + r.m[1][1] * a.m[1][2]);
    return r;
}

struct V3 {
    double x = 0, y = 0, z = 0;
};
static V3 operator-(V3 a, V3 b) { return { a.x - b.x, a.y - b.y, a.z - b.z }; }
static double norm3(V3 a) { return std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z); }

struct Quat {
    double w = 1, x = 0, y = 0, z = 0;
};

Quat operator*(Quat a, Quat b) // Hamilton product
{
    return { a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
             a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
             a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
             a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w };
}
Quat conj(Quat q) { return { q.w, -q.x, -q.y, -q.z }; }
double qnorm(Quat q) { return std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z); }
double qdist(Quat a, Quat b)
{
    return qnorm({ a.w - b.w, a.x - b.x, a.y - b.y, a.z - b.z });
}

/* Unit axis n, angle theta: q = (cos theta/2, n sin theta/2). The HALF
 * angle is the whole story of the double cover. */
Quat axis_angle(V3 n, double theta)
{
    const double s = std::sin(theta / 2), k = 1.0 / norm3(n);
    return { std::cos(theta / 2), n.x * k * s, n.y * k * s, n.z * k * s };
}

V3 rotate(Quat q, V3 v)
{
    Quat r = q * Quat{ 0, v.x, v.y, v.z } * conj(q);
    return { r.x, r.y, r.z };
}

/* The SU(2) representation: q = w + xi + yj + zk  ->  w I - i(x sx + y sy + z sz). */
using C = std::complex<double>;
using M2 = std::array<C, 4>; // row-major 2x2

M2 su2(Quat q)
{
    const C i(0, 1);
    return { C(q.w) - i * q.z, -C(q.y) - i * q.x, C(q.y) - i * q.x, C(q.w) + i * q.z };
}
M2 mul(const M2& a, const M2& b)
{
    return { a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3],
             a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3] };
}
double mdist(const M2& a, const M2& b)
{
    double d = 0;
    for (int k = 0; k < 4; ++k) d = std::max(d, std::abs(a[k] - b[k]));
    return d;
}

Quat slerp(Quat a, Quat b, double t)
{
    double c = a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z;
    if (c < 0) { b = { -b.w, -b.x, -b.y, -b.z }; c = -c; } // shortest arc: q ~ -q
    if (c > 0.9995) { // nearly equal ends: sin(th) -> 0, so lerp and normalize instead
        Quat q{ a.w + (b.w - a.w) * t, a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t };
        const double n = std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
        return { q.w / n, q.x / n, q.y / n, q.z / n };
    }
    const double th = std::acos(c);
    const double sa = std::sin((1 - t) * th) / std::sin(th), sb = std::sin(t * th) / std::sin(th);
    return { sa * a.w + sb * b.w, sa * a.x + sb * b.x, sa * a.y + sb * b.y, sa * a.z + sb * b.z };
}

Quat nlerp(Quat a, Quat b, double t)
{
    Quat q{ a.w + (b.w - a.w) * t, a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t };
    const double n = qnorm(q);
    return { q.w / n, q.x / n, q.y / n, q.z / n };
}

double angle_between(Quat a, Quat b)
{
    double c = std::fabs(a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z);
    return 2 * std::acos(std::min(1.0, c));
}

void run()
{
    harness::section("Chapter 3: homogeneous coordinates, quaternions, SU(2)");
    const double pi = std::acos(-1.0);
    const Mat3 world = Mat3::translation({ 100, 50 }) * Mat3::rotation(pi / 2);
    const Mat3 id = world * rigid_inverse(world);
    const V2 p = world.apply({ 1, 0 }, 1), d = world.apply({ 1, 0 }, 0);
    std::cout << "    T*R maps point (1,0,1) -> (" << fx(p.x, 2) << ", " << fx(p.y, 2)
              << "), direction (1,0,0) -> (" << fx(d.x, 2) << ", " << fx(d.y, 2) << ")\n";
    std::cout << "    |M * rigid_inverse(M) - I|_max = " << sci(id.max_abs_diff(Mat3{})) << "\n";
    EXPECT(id.max_abs_diff(Mat3{}) < 1e-12);
    EXPECT(std::fabs(p.x - 100) < 1e-12 && std::fabs(p.y - 51) < 1e-12);
    EXPECT(std::fabs(d.x) < 1e-12 && std::fabs(d.y - 1) < 1e-12);
    const Mat3 tr = Mat3::translation({ 1, 0 }) * Mat3::rotation(pi / 2);
    const Mat3 rt = Mat3::rotation(pi / 2) * Mat3::translation({ 1, 0 });
    EXPECT(tr.max_abs_diff(rt) > 0.5); // affine maps do not commute
    EXPECT((Mat3::rotation(0.3) * Mat3::rotation(0.4)).max_abs_diff(Mat3::rotation(0.7)) < 1e-15);

    // Quaternion algebra: i^2 = j^2 = k^2 = ijk = -1.
    const Quat I{ 0, 1, 0, 0 }, J{ 0, 0, 1, 0 }, K{ 0, 0, 0, 1 }, minus1{ -1, 0, 0, 0 };
    EXPECT(qdist(I * I, minus1) == 0 && qdist(J * J, minus1) == 0 && qdist(I * J * K, minus1) == 0);

    // Rotation of a vector, composition, and agreement with SU(2) matrices.
    std::mt19937 rng(7);
    std::normal_distribution<double> g(0, 1);
    double worst_rot = 0, worst_hom = 0, worst_unit = 0;
    for (int t = 0; t < 1000; ++t) {
        Quat a = axis_angle({ g(rng), g(rng), g(rng) }, g(rng) * 2);
        Quat b = axis_angle({ g(rng), g(rng), g(rng) }, g(rng) * 2);
        V3 v{ g(rng), g(rng), g(rng) };
        worst_rot = std::max(worst_rot, norm3(rotate(b * a, v) - rotate(b, rotate(a, v))));
        worst_hom = std::max(worst_hom, mdist(su2(a * b), mul(su2(a), su2(b))));
        M2 u = su2(a);
        C det = u[0] * u[3] - u[1] * u[2];
        worst_unit = std::max(worst_unit, std::abs(det - C(1)));
    }
    std::cout << "    1000 random pairs: |R(ba)v - R(b)R(a)v| <= " << sci(worst_rot)
              << ", |U(ab) - U(a)U(b)| <= " << sci(worst_hom) << ", |det U - 1| <= "
              << sci(worst_unit) << "\n";
    EXPECT(worst_rot < 1e-12 && worst_hom < 1e-12 && worst_unit < 1e-12);

    // The double cover: 2*pi is -1 on the spinor, identity on vectors.
    const V3 axis{ 0, 0, 1 };
    const Quat q2pi = axis_angle(axis, 2 * pi), q4pi = axis_angle(axis, 4 * pi);
    const V3 v{ 1, 2, 3 };
    std::cout << "    rotate by 2pi about z: q = (" << fx(q2pi.w, 3) << ", " << fx(q2pi.z, 3)
              << "k), vector moved by " << sci(norm3(rotate(q2pi, v) - v))
              << "; by 4pi: q = (" << fx(q4pi.w, 3) << ", " << fx(q4pi.z, 3) << "k)\n";
    EXPECT(qdist(q2pi, minus1) < 1e-12 && qdist(q4pi, Quat{}) < 1e-12);
    EXPECT(norm3(rotate(q2pi, v) - v) < 1e-12);

    // pi about x then pi about y vs the other order: same rotation, opposite spinors.
    const Quat rx = axis_angle({ 1, 0, 0 }, pi), ry = axis_angle({ 0, 1, 0 }, pi);
    const Quat xy = ry * rx, yx = rx * ry;
    std::cout << "    R_y(pi)R_x(pi) = " << fx(xy.z, 3) << "k, R_x(pi)R_y(pi) = " << fx(yx.z, 3)
              << "k: same SO(3) rotation, spinors differ by a sign\n";
    EXPECT(std::fabs(xy.z + 1) < 1e-12 && std::fabs(yx.z - 1) < 1e-12); // ji = -k, ij = +k
    EXPECT(norm3(rotate(xy, v) - rotate(yx, v)) < 1e-12);

    // slerp has constant angular velocity; nlerp does not.
    const Quat a = Quat{}, b = axis_angle({ 0, 1, 0 }, 2.5);
    double smin = 1e9, smax = 0, nmin = 1e9, nmax = 0;
    for (int k = 0; k < 10; ++k) {
        double ds = angle_between(slerp(a, b, k / 10.0), slerp(a, b, (k + 1) / 10.0));
        double dn = angle_between(nlerp(a, b, k / 10.0), nlerp(a, b, (k + 1) / 10.0));
        smin = std::min(smin, ds);
        smax = std::max(smax, ds);
        nmin = std::min(nmin, dn);
        nmax = std::max(nmax, dn);
    }
    std::cout << "    2.5 rad in 10 steps: slerp step " << fx(smin, 4) << ".." << fx(smax, 4)
              << " rad, nlerp step " << fx(nmin, 4) << ".." << fx(nmax, 4) << " rad\n";
    EXPECT(smax - smin < 1e-12 && nmax / nmin > 1.3);
}
} // namespace ch3

/* ===========================================================================
 * CHAPTER 4 — concepts: constraints, subsumption, compile-time evaluation
 * ===========================================================================
 */
namespace ch4 {

template <typename V>
concept VectorSpace = requires(V a, V b, double s) {
    { a + b } -> std::same_as<V>;
    { a - b } -> std::same_as<V>;
    { a * s } -> std::same_as<V>;
};

/* A refinement: a vector space with an inner product. */
template <typename V>
concept InnerProductSpace = VectorSpace<V> && requires(V a, V b) {
    { dot(a, b) } -> std::convertible_to<double>;
};

template <VectorSpace V>
constexpr V lerp(V a, V b, double t)
{
    return a + (b - a) * t;
}

struct GenericTag {};
struct EuclidTag {};
template <VectorSpace V>
GenericTag norm_kind(V) { return {}; }
template <InnerProductSpace V>
EuclidTag norm_kind(V) { return {}; } // more constrained: wins by subsumption

static_assert(VectorSpace<double> && VectorSpace<V2>);
static_assert(!VectorSpace<std::string>, "string + string exists, string * double does not");
static_assert(InnerProductSpace<V2> && !InnerProductSpace<double>);
static_assert(std::is_same_v<decltype(norm_kind(V2{})), EuclidTag>);
static_assert(std::is_same_v<decltype(norm_kind(1.0)), GenericTag>);
static_assert(lerp(0.0, 10.0, 0.25) == 2.5, "evaluated by the compiler");

void run()
{
    harness::section("Chapter 4: concepts and subsumption");
    const V2 m = lerp(V2{ 0, 0 }, V2{ 10, 20 }, 0.25);
    std::cout << "    lerp<V2>((0,0),(10,20),0.25) = (" << m.x << ", " << m.y
              << "); lerp<double> folded at compile time\n"
              << "    norm_kind(V2) -> InnerProductSpace overload (subsumption);"
                 " VectorSpace<std::string> = false\n";
    EXPECT(m.x == 2.5 && m.y == 5.0);
}
} // namespace ch4

/* ===========================================================================
 * CHAPTER 5 — vtable layout, devirtualization, indirect-branch prediction
 * ===========================================================================
 */
namespace ch5 {

struct Shape {
    virtual ~Shape() = default;
    virtual float area() const = 0;
    float scale = 1;
};
struct Circle final : Shape {
    float r = 1;
    float area() const override { return 3.14159265f * r * r * scale; }
};
struct Square final : Shape {
    float s = 1;
    float area() const override { return s * s * scale; }
};
struct Plain {
    float scale = 1;
};

/* Read the vptr (the first word of the object, Itanium ABI) by copying the
 * object representation — memcpy of bytes, not a pointer cast. */
const void* vptr_of(const Shape& s)
{
    const void* p;
    std::memcpy(&p, static_cast<const void*>(&s), sizeof p);
    return p;
}

std::string slurp(const char* path)
{
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

std::string asm_body(const std::string& text, const std::string& fn)
{
    std::istringstream in(text);
    std::string line, body;
    bool inside = false;
    while (std::getline(in, line)) {
        bool label = !line.empty() && line.back() == ':' && line[0] != '.' && line[0] != '\t';
        if (label) {
            if (inside) break;
            inside = (line == fn + ":");
            continue;
        }
        if (inside) body += line + "\n";
    }
    return body;
}

[[gnu::noinline]] float sum_areas(const std::vector<const Shape*>& v)
{
    float s = 0;
    for (const Shape* p : v) s += p->area();
    return s;
}

void run(const char* asm_path)
{
    harness::section("Chapter 5: vtables, devirtualization, branch prediction");
    Circle c1, c2;
    Square sq;
    const void* vc1 = vptr_of(c1);
    const void* vc2 = vptr_of(c2);
    const void* vsq = vptr_of(sq);
    // Itanium: vptr points at the first virtual slot; slot[-1] is the RTTI
    // pointer, slot[-2] the offset-to-top. ABI-specific, not portable C++.
    const void* const* table = static_cast<const void* const*>(vc1);
    const void* rtti = table[-1];
    const auto offset_to_top = reinterpret_cast<std::intptr_t>(table[-2]);
    const auto scale_offset = reinterpret_cast<const char*>(&c1.scale) - reinterpret_cast<const char*>(&c1);
    std::cout << "    sizeof(Plain) = " << sizeof(Plain) << ", sizeof(Circle) = " << sizeof(Circle)
              << " (vptr + scale + r), offset of scale = " << scale_offset << "\n"
              << "    two Circles share a vptr: " << (vc1 == vc2 ? "yes" : "no")
              << "; Square's differs: " << (vc1 != vsq ? "yes" : "no")
              << "; vtable[-1] == &typeid(Circle): " << (rtti == &typeid(Circle) ? "yes" : "no")
              << "; vtable[-2] (offset-to-top) = " << offset_to_top << "\n";
    EXPECT(sizeof(Circle) == 16 && sizeof(Plain) == 4 && scale_offset == 8);
    EXPECT(vc1 == vc2 && vc1 != vsq);
    EXPECT(rtti == &typeid(Circle) && offset_to_top == 0);

    if (asm_path != nullptr) {
        const std::string text = slurp(asm_path);
        struct Row {
            const char* fn;
            const char* must;
            const char* must_not;
            const char* meaning;
        };
        const Row rows[] = {
            { "area_via_base", "jmp\t*16(%rax)", "", "indirect jump through vtable slot 2" },
            { "area_via_final", "mulss", "*", "final: devirtualized and inlined" },
            { "area_via_nonfinal", "cmpq", "", "speculative: compare slot, inline on hit" },
            { "area_local_object", "ret", "*", "known dynamic type: constant-folded" },
        };
        for (const Row& r : rows) {
            const std::string body = asm_body(text, r.fn);
            bool ok = !body.empty() && body.find(r.must) != std::string::npos &&
                      (*r.must_not == '\0' || body.find(r.must_not) == std::string::npos);
            std::cout << "    [" << (ok ? "ok" : "!!") << "] " << std::left << std::setw(19) << r.fn
                      << std::right << r.meaning << "\n";
            harness::expect(ok, r.meaning, __LINE__);
        }
    } else {
        std::cout << "    SKIP devirtualization asm checks (run via `make theory`)\n";
    }

    // Indirect-branch prediction: same two objects, sorted vs random order.
    const std::size_t n = kSanitized ? 200000 : 2000000;
    std::vector<const Shape*> sorted(n), shuffled(n);
    for (std::size_t i = 0; i < n; ++i) sorted[i] = (i < n / 2) ? static_cast<const Shape*>(&c1) : &sq;
    shuffled = sorted;
    std::shuffle(shuffled.begin(), shuffled.end(), std::mt19937(1));
    float r1 = 0, r2 = 0;
    const double t_sorted = harness::best_ms([&] { r1 = sum_areas(sorted); });
    const double t_shuffled = harness::best_ms([&] { r2 = sum_areas(shuffled); });
    std::cout << "    " << n << " virtual calls, 2 types: sorted " << fx(t_sorted * 1e6 / n, 2)
              << " ns/call, shuffled " << fx(t_shuffled * 1e6 / n, 2) << " ns/call ("
              << fx(t_shuffled / t_sorted, 1) << "x: indirect-branch mispredictions)\n";
    harness::keep(r1 + r2);
    if (!kSanitized) EXPECT(t_shuffled > 1.3 * t_sorted);
}
} // namespace ch5

/* ===========================================================================
 * CHAPTER 6 — move semantics: elision, const moves, O(1) transfer
 * ===========================================================================
 */
namespace ch6 {

struct Buffer {
    static inline int copies = 0, moves = 0;
    std::vector<float> data;
    explicit Buffer(std::size_t n) : data(n) {}
    Buffer(const Buffer& o) : data(o.data) { ++copies; }
    Buffer(Buffer&& o) noexcept : data(std::move(o.data)) { ++moves; }
    Buffer& operator=(const Buffer&) = delete;
    Buffer& operator=(Buffer&&) = delete;
    static void reset() { copies = moves = 0; }
};

Buffer make_prvalue() { return Buffer(1000); }
Buffer make_named()
{
    Buffer b(1000);
    b.data[0] = 1;
    return b; // NRVO: permitted, not guaranteed
}

void run()
{
    harness::section("Chapter 6: move semantics");
    Buffer::reset();
    Buffer a = make_prvalue();
    const int pc = Buffer::copies, pm = Buffer::moves;
    Buffer::reset();
    Buffer b = make_named();
    const int nc = Buffer::copies, nm = Buffer::moves;
    Buffer::reset();
    const Buffer frozen(10);
    Buffer c = std::move(frozen); // const&& binds to the COPY constructor
    const int cc = Buffer::copies, cm = Buffer::moves;
    std::cout << "    return prvalue : " << pc << " copies, " << pm << " moves (guaranteed elision)\n"
              << "    return named   : " << nc << " copies, " << nm << " moves (NRVO applied)\n"
              << "    std::move(const): " << cc << " copies, " << cm << " moves (silently a copy)\n";
    EXPECT(pc == 0 && pm == 0);
    EXPECT(nc == 0 && nm <= 1);
    EXPECT(cc == 1 && cm == 0);
    harness::keep(a.data.size() + b.data.size() + c.data.size());

    const std::size_t n = kSanitized ? 1000000 : 16000000;
    std::vector<float> big(n, 1.0f);
    const float* before = big.data();
    std::vector<float> copy, moved;
    const double t_copy = harness::best_ms([&] { copy = big; }, 1);
    const double t_move = harness::best_ms([&] { moved = std::move(big); }, 1);
    std::cout << "    " << n * 4 / 1000000 << " MB vector: copy " << fx(t_copy, 2) << " ms, move "
              << fx(t_move * 1000, 2) << " us; moved.data() == old data(): "
              << (moved.data() == before ? "yes" : "no") << ", source empty: "
              << (big.empty() ? "yes" : "no") << "\n";
    EXPECT(moved.data() == before && big.empty() && copy.size() == n);
    if (!kSanitized) EXPECT(t_copy > 100 * t_move);
}
} // namespace ch6

/* ===========================================================================
 * CHAPTER 7 — the cache hierarchy, bandwidth, AoS vs SoA
 * ===========================================================================
 */
namespace ch7 {

struct alignas(64) Node {
    Node* next;
};

/* Latency: chase a random single-cycle permutation (Sattolo's algorithm),
 * one node per cache line, so neither the prefetcher nor parallelism help. */
double chase_ns(std::size_t bytes, std::size_t steps)
{
    const std::size_t n = bytes / sizeof(Node);
    std::vector<Node> nodes(n);
    std::vector<std::size_t> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::mt19937_64 rng(42);
    for (std::size_t i = n - 1; i > 0; --i) {
        std::uniform_int_distribution<std::size_t> pick(0, i - 1);
        std::swap(perm[i], perm[pick(rng)]);
    }
    for (std::size_t i = 0; i < n; ++i) nodes[i].next = &nodes[perm[i]];
    Node* p = &nodes[0];
    for (std::size_t i = 0; i < n; ++i) p = p->next; // warm
    const double ms = harness::best_ms([&] {
        for (std::size_t i = 0; i < steps; ++i) p = p->next;
    });
    harness::keep(p);
    return ms * 1e6 / static_cast<double>(steps);
}

double stream_gbs(std::size_t bytes)
{
    std::vector<float> a(bytes / sizeof(float), 1.0f);
    float s = 0;
    const double ms = harness::best_ms([&] {
        float acc0 = 0, acc1 = 0, acc2 = 0, acc3 = 0;
        for (std::size_t i = 0; i + 3 < a.size(); i += 4) {
            acc0 += a[i];
            acc1 += a[i + 1];
            acc2 += a[i + 2];
            acc3 += a[i + 3];
        }
        s = acc0 + acc1 + acc2 + acc3;
    });
    harness::keep(s);
    return static_cast<double>(bytes) / (ms * 1e6);
}

struct ParticleAoS { // same layout as the course's ParticleAoS
    float px = 0, py = 0, vx = 0, vy = 0;
    float lifetime = 0, size = 1;
    std::uint32_t color = 0xFFFFFFFF;
    bool active = true;
};
static_assert(sizeof(ParticleAoS) == 32, "29 bytes of fields, padded to 32");

void run()
{
    harness::section("Chapter 7: latency staircase, bandwidth, AoS vs SoA");
    const std::size_t sizes[] = { 16u << 10, 256u << 10, 4u << 20, 64u << 20 };
    const std::size_t steps = kSanitized ? 200000 : 4000000;
    std::vector<double> lat;
    std::cout << "    pointer chase (ns/load):";
    for (std::size_t s : sizes) {
        if (kSanitized && s > (4u << 20)) break;
        lat.push_back(chase_ns(s, steps));
        std::cout << "  " << (s >= (1u << 20) ? std::to_string(s >> 20) + "MB" : std::to_string(s >> 10) + "KB")
                  << "=" << fx(lat.back(), 1);
    }
    std::cout << "\n";
    if (!kSanitized) EXPECT(lat.back() > 4 * lat.front());

    const double bw = stream_gbs(kSanitized ? (8u << 20) : (256u << 20));
    std::cout << "    streaming read, " << (kSanitized ? 8 : 256) << " MB: " << fx(bw, 1) << " GB/s\n";

    const std::size_t n = kSanitized ? 200000 : 4000000;
    const int steps_p = 10;
    const float dt = 1.0f / 60.0f;
    std::vector<ParticleAoS> aos(n);
    std::vector<float> px(n, 0), py(n, 0), vx(n), vy(n);
    for (std::size_t i = 0; i < n; ++i) {
        aos[i].vx = vx[i] = static_cast<float>(i % 100) * 0.01f;
        aos[i].vy = vy[i] = 0.5f;
    }
    const double t_aos = harness::best_ms([&] {
        for (int s = 0; s < steps_p; ++s)
            for (auto& p : aos) {
                p.px += p.vx * dt;
                p.py += p.vy * dt;
            }
    });
    const double t_soa = harness::best_ms([&] {
        for (int s = 0; s < steps_p; ++s)
            for (std::size_t i = 0; i < n; ++i) {
                px[i] += vx[i] * dt;
                py[i] += vy[i] * dt;
            }
    });
    // Traffic model per particle-step: AoS reads 32 B and writes back 32 B
    // (whole dirty lines); SoA reads 16 B and writes back 8 B.
    const double ups = static_cast<double>(n) * steps_p;
    const double aos_gbs = ups * 64 / (t_aos * 1e6), soa_gbs = ups * 24 / (t_soa * 1e6);
    std::cout << "    " << n << " particles x " << steps_p << " steps: AoS " << fx(t_aos, 1)
              << " ms (" << fx(aos_gbs, 1) << " GB/s of line traffic), SoA " << fx(t_soa, 1)
              << " ms (" << fx(soa_gbs, 1) << " GB/s); speedup " << fx(t_aos / t_soa, 2)
              << "x, traffic model predicts 2.67x\n";
    EXPECT(std::fabs(aos[n - 1].px - px[n - 1]) < 1e-6f);
    if (!kSanitized) EXPECT(t_aos > 1.2 * t_soa);
}
} // namespace ch7

/* ===========================================================================
 * CHAPTER 8 — ECS archetypes vs hash-map component tables
 * ===========================================================================
 */
namespace ch8 {
using Entity = std::uint32_t;
enum : unsigned { kPos = 1u, kVel = 2u, kHp = 4u };

/* Map-per-component storage, as in the course's World. */
struct MapWorld {
    std::unordered_map<Entity, V2> pos, vel;
    std::unordered_map<Entity, int> hp;
    void move(double dt)
    {
        for (auto& [e, v] : vel) {
            auto it = pos.find(e);
            if (it != pos.end()) it->second = it->second + v * dt;
        }
    }
};

/* Archetype storage: entities with the same component SET share a table
 * whose columns are dense arrays (SoA). A query visits whole tables. */
struct Archetype {
    unsigned sig = 0;
    std::vector<Entity> ents;
    std::vector<V2> pos, vel;
    std::vector<int> hp;
    std::size_t size() const { return ents.size(); }
};

class ArchetypeWorld {
public:
    Entity create(unsigned sig, V2 p, V2 v, int h)
    {
        const Entity e = static_cast<Entity>(where_.size());
        const int a = table_for(sig);
        push_row(archs_[a], e, p, v, h);
        where_.push_back({ a, archs_[a].size() - 1 });
        return e;
    }

    /* Adding a component MOVES the entity to another archetype:
     * O(#components) copy + swap-remove from the old table. */
    void add_velocity(Entity e, V2 v)
    {
        auto [a, row] = where_[e];
        if (archs_[a].sig & kVel) return;
        const int b = table_for(archs_[a].sig | kVel);
        Archetype& from = archs_[a]; // after table_for: no more reallocation
        push_row(archs_[b], e, (from.sig & kPos) ? from.pos[row] : V2{}, v,
                 (from.sig & kHp) ? from.hp[row] : 0);
        where_[e] = { b, archs_[b].size() - 1 };
        swap_remove(from, row);
        ++migrations_;
    }

    template <typename F>
    void each(unsigned required, F&& f)
    {
        for (Archetype& a : archs_)
            if ((a.sig & required) == required) f(a);
    }

    void move(double dt)
    {
        each(kPos | kVel, [dt](Archetype& a) {
            for (std::size_t i = 0; i < a.size(); ++i) a.pos[i] = a.pos[i] + a.vel[i] * dt;
        });
    }

    bool locations_consistent() const
    {
        for (std::size_t e = 0; e < where_.size(); ++e) {
            auto [a, row] = where_[e];
            if (row >= archs_[a].size() || archs_[a].ents[row] != e) return false;
        }
        return true;
    }
    V2 position(Entity e) const { return archs_[where_[e].first].pos[where_[e].second]; }
    std::size_t tables() const { return archs_.size(); }
    long migrations() const { return migrations_; }

private:
    int table_for(unsigned sig)
    {
        for (std::size_t i = 0; i < archs_.size(); ++i)
            if (archs_[i].sig == sig) return static_cast<int>(i);
        archs_.push_back(Archetype{});
        archs_.back().sig = sig;
        return static_cast<int>(archs_.size() - 1);
    }
    static void push_row(Archetype& a, Entity e, V2 p, V2 v, int h)
    {
        a.ents.push_back(e);
        if (a.sig & kPos) a.pos.push_back(p);
        if (a.sig & kVel) a.vel.push_back(v);
        if (a.sig & kHp) a.hp.push_back(h);
    }
    void swap_remove(Archetype& a, std::size_t row)
    {
        const std::size_t last = a.size() - 1;
        if (row != last) {
            a.ents[row] = a.ents[last];
            if (a.sig & kPos) a.pos[row] = a.pos[last];
            if (a.sig & kVel) a.vel[row] = a.vel[last];
            if (a.sig & kHp) a.hp[row] = a.hp[last];
            where_[a.ents[row]].second = row;
        }
        a.ents.pop_back();
        if (a.sig & kPos) a.pos.pop_back();
        if (a.sig & kVel) a.vel.pop_back();
        if (a.sig & kHp) a.hp.pop_back();
    }

    std::vector<Archetype> archs_;
    std::vector<std::pair<int, std::size_t>> where_;
    long migrations_ = 0;
};

void run()
{
    harness::section("Chapter 8: archetype ECS vs hash-map tables");
    const Entity n = kSanitized ? 20000 : 200000;
    MapWorld mw;
    ArchetypeWorld aw;
    for (Entity e = 0; e < n; ++e) {
        const V2 p{ double(e), 0 }, v{ 1, double(e % 7) };
        const unsigned sig = kPos | (e % 2 ? kVel : 0u) | (e % 3 ? kHp : 0u);
        aw.create(sig, p, v, 100);
        mw.pos[e] = p;
        if (sig & kVel) mw.vel[e] = v;
        if (sig & kHp) mw.hp[e] = 100;
    }
    const int frames = 20;
    const double t_map = harness::best_ms([&] { for (int f = 0; f < frames; ++f) mw.move(0.01); }, 1);
    const double t_arch = harness::best_ms([&] { for (int f = 0; f < frames; ++f) aw.move(0.01); }, 1);
    double max_diff = 0;
    for (Entity e = 0; e < n; ++e) max_diff = std::max(max_diff, len(aw.position(e) - mw.pos[e]));
    std::cout << "    " << n << " entities in " << aw.tables() << " archetypes; " << frames
              << " movement frames: hash maps " << fx(t_map, 2) << " ms, archetypes " << fx(t_arch, 2)
              << " ms (" << fx(t_map / t_arch, 1) << "x); max |diff| = " << max_diff << "\n";
    EXPECT(max_diff == 0.0);
    EXPECT(aw.tables() == 4);
    if (!kSanitized) EXPECT(t_map > 2 * t_arch);

    for (Entity e = 0; e < n; e += 4) aw.add_velocity(e, V2{ 0, 1 });
    std::cout << "    add_velocity to every 4th entity: " << aw.migrations()
              << " migrations, entity->(table,row) index consistent: "
              << (aw.locations_consistent() ? "yes" : "no") << "\n";
    EXPECT(aw.locations_consistent() && aw.migrations() == static_cast<long>(n / 4));
}
} // namespace ch8

/* ===========================================================================
 * CHAPTER 9 — the accumulator as a phase accumulator; interpolation as a
 * reconstruction filter; float clocks; the spiral of death
 * ===========================================================================
 */
namespace ch9 {

/* Integer ticks: 1 tick = 1/6000 s, so 60 Hz = 100 ticks and 50 Hz = 120. */
struct LoopResult {
    std::vector<int> steps;
    std::vector<double> shown_raw, shown_interp;
    long sim_ticks = 0, acc = 0, real_ticks = 0;
};

LoopResult run_loop(const std::vector<long>& frames, long dt, double speed)
{
    LoopResult r;
    double prev = 0, cur = 0;
    for (long frame : frames) {
        r.real_ticks += frame;
        r.acc += frame;
        int steps = 0;
        while (r.acc >= dt) {
            prev = cur;
            cur += speed * static_cast<double>(dt);
            r.acc -= dt;
            r.sim_ticks += dt;
            ++steps;
        }
        const double alpha = static_cast<double>(r.acc) / static_cast<double>(dt);
        r.steps.push_back(steps);
        r.shown_raw.push_back(cur);
        r.shown_interp.push_back(prev + (cur - prev) * alpha);
    }
    return r;
}

double stddev_of_diffs(const std::vector<double>& x, std::size_t skip)
{
    std::vector<double> d;
    for (std::size_t i = skip + 1; i < x.size(); ++i) d.push_back(x[i] - x[i - 1]);
    double m = std::accumulate(d.begin(), d.end(), 0.0) / static_cast<double>(d.size());
    double s = 0;
    for (double v : d) s += (v - m) * (v - m);
    return std::sqrt(s / static_cast<double>(d.size()));
}

void run()
{
    harness::section("Chapter 9: fixed timestep as a sampling problem");
    // 60 Hz simulation shown on a 50 Hz display for 1 s (50 frames).
    std::vector<long> frames(50, 120);
    LoopResult r = run_loop(frames, 100, 0.01);
    std::cout << "    steps per 50 Hz frame:";
    for (int k = 0; k < 10; ++k) std::cout << " " << r.steps[k];
    std::cout << " ...  (" << std::accumulate(r.steps.begin(), r.steps.end(), 0) << " steps in 1 s)\n";
    EXPECT(std::accumulate(r.steps.begin(), r.steps.end(), 0) == 60);
    EXPECT(r.sim_ticks + r.acc == r.real_ticks); // nothing created or lost

    // Spectrum of the displayed per-frame motion without interpolation
    // (proportional to steps per frame): DFT over 1 s, so bin k = k Hz.
    const double pi = std::acos(-1.0);
    std::vector<int> lines_hz;
    for (int k = 1; k < 25; ++k) {
        std::complex<double> s = 0;
        for (std::size_t i = 0; i < r.steps.size(); ++i)
            s += double(r.steps[i]) * std::exp(std::complex<double>(0, -2 * pi * k * double(i) / 50.0));
        if (std::abs(s) > 1e-6) lines_hz.push_back(k);
    }
    const int peak = lines_hz.empty() ? 0 : lines_hz.front();
    const double sd_raw = stddev_of_diffs(r.shown_raw, 1), sd_int = stddev_of_diffs(r.shown_interp, 1);
    std::cout << "    displayed motion per frame: stddev " << fx(sd_raw, 4) << " (no interpolation) vs "
              << sci(sd_int) << " (interpolated); judder spectrum has lines at";
    for (int k : lines_hz) std::cout << " " << k;
    std::cout << " Hz\n";
    EXPECT(peak == 10 && lines_hz.size() == 2 && lines_hz[1] == 20);
    EXPECT(sd_raw > 0.3 && sd_int < 1e-12);

    // Float clocks drift: one hour of t += 1/60 in float and double.
    float tf = 0;
    double td = 0;
    for (int i = 0; i < 216000; ++i) {
        tf += 1.0f / 60.0f;
        td += 1.0 / 60.0;
    }
    std::cout << "    1 h of t += 1/60: float t = " << fx(tf, 3) << " s (error " << fx(tf - 3600.0, 3)
              << " s), double error " << sci(td - 3600.0) << " s\n";
    EXPECT(std::fabs(tf - 3600.0) > 1.0 && std::fabs(td - 3600.0) < 1e-6);

    // Spiral of death: each step costs 1.2 dt of real time.
    long acc = 0;
    int steps = 1;
    std::vector<int> unclamped, clamped;
    for (int f = 0; f < 12; ++f) {
        acc += 100 + 120 * steps; // render cost + cost of last frame's steps
        steps = static_cast<int>(acc / 100);
        acc %= 100;
        unclamped.push_back(steps);
    }
    acc = 0;
    steps = 1;
    for (int f = 0; f < 12; ++f) {
        long frame = std::min<long>(100 + 120 * steps, 250); // clamp frame time
        acc += frame;
        steps = static_cast<int>(acc / 100);
        acc %= 100;
        clamped.push_back(steps);
    }
    std::cout << "    step cost 1.2 dt, steps/frame unclamped:";
    for (int s : unclamped) std::cout << " " << s;
    std::cout << "; frame time clamped to 2.5 dt:";
    for (int s : clamped) std::cout << " " << s;
    std::cout << "\n";
    EXPECT(unclamped.back() > 40 && *std::max_element(clamped.begin(), clamped.end()) <= 3);
}
} // namespace ch9

/* ===========================================================================
 * CHAPTER 10 — an event bus with RAII subscriptions and one-frame delay
 * ===========================================================================
 */
namespace ch10 {

class EventBus {
public:
    class Subscription {
    public:
        Subscription() = default;
        Subscription(EventBus* bus, std::type_index t, std::size_t id) : bus_(bus), type_(t), id_(id) {}
        Subscription(Subscription&& o) noexcept : bus_(o.bus_), type_(o.type_), id_(o.id_) { o.bus_ = nullptr; }
        Subscription& operator=(Subscription&& o) noexcept
        {
            if (this == &o) return *this; // s = std::move(s) must not unsubscribe
            reset();
            bus_ = o.bus_;
            type_ = o.type_;
            id_ = o.id_;
            o.bus_ = nullptr;
            return *this;
        }
        Subscription(const Subscription&) = delete;
        Subscription& operator=(const Subscription&) = delete;
        ~Subscription() { reset(); }
        void reset()
        {
            if (bus_) bus_->unsubscribe(type_, id_);
            bus_ = nullptr;
        }

    private:
        EventBus* bus_ = nullptr;
        std::type_index type_ = typeid(void);
        std::size_t id_ = 0;
    };

    template <typename E>
    [[nodiscard]] Subscription subscribe(std::function<void(const E&)> fn)
    {
        const std::size_t id = next_id_++;
        handlers_[typeid(E)].push_back(
            { id, true, [f = std::move(fn)](const void* e) { f(*static_cast<const E*>(e)); } });
        return Subscription(this, typeid(E), id);
    }

    /* Deferred: queued for the NEXT dispatch(), even when published from
     * inside a handler. */
    template <typename E>
    void publish(E event)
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

    std::size_t live_handlers() const
    {
        std::size_t n = 0;
        for (const auto& [t, v] : handlers_)
            for (const auto& h : v) n += h.alive;
        return n;
    }

private:
    struct Handler {
        std::size_t id;
        bool alive;
        std::function<void(const void*)> fn;
    };

    void deliver(std::type_index t, const void* e)
    {
        auto it = handlers_.find(t);
        if (it == handlers_.end()) return;
        // Hold a reference, not the iterator: a handler that subscribes to a
        // new type may rehash the map, which invalidates iterators but not
        // references to elements. Index loop + copy: handlers may also
        // subscribe/unsubscribe to this type while we run.
        std::vector<Handler>& list = it->second;
        for (std::size_t i = 0; i < list.size(); ++i) {
            if (!list[i].alive) continue;
            auto fn = list[i].fn;
            fn(e);
        }
    }
    void unsubscribe(std::type_index t, std::size_t id)
    {
        for (auto& h : handlers_[t])
            if (h.id == id) h.alive = false;
    }
    void compact()
    {
        for (auto& [t, v] : handlers_)
            v.erase(std::remove_if(v.begin(), v.end(), [](const Handler& h) { return !h.alive; }), v.end());
    }

    std::unordered_map<std::type_index, std::vector<Handler>> handlers_;
    std::vector<std::function<void()>> pending_;
    std::size_t next_id_ = 1;
};

struct Damaged {
    int entity, amount;
};
struct Ping {
    int hop;
};
struct Pong {
    int hop;
};

void run()
{
    harness::section("Chapter 10: event bus — lifetimes, reentrancy, feedback");
    EventBus bus;
    int audio = 0, ui = 0;
    auto s_audio = bus.subscribe<Damaged>([&](const Damaged&) { ++audio; });
    {
        auto s_ui = bus.subscribe<Damaged>([&](const Damaged& d) { ui += d.amount; });
        bus.publish(Damaged{ 42, 12 });
        bus.dispatch();
    } // s_ui destroyed: the UI panel closed, its handler must never run again
    bus.publish(Damaged{ 42, 5 });
    bus.dispatch();
    std::cout << "    audio heard " << audio << " hits, UI saw " << ui
              << " damage (unsubscribed by RAII after the first)\n";
    EXPECT(audio == 2 && ui == 12 && bus.live_handlers() == 1);

    // A feedback cycle Ping -> Pong -> Ping. Immediate dispatch would recurse
    // forever; the double-buffered queue makes it a z^-1 delay line.
    std::vector<std::size_t> per_frame;
    auto s1 = bus.subscribe<Ping>([&](const Ping& p) { bus.publish(Pong{ p.hop + 1 }); });
    auto s2 = bus.subscribe<Pong>([&](const Pong& p) { bus.publish(Ping{ p.hop + 1 }); });
    bus.publish(Ping{ 0 });
    for (int f = 0; f < 5; ++f) per_frame.push_back(bus.dispatch());
    std::cout << "    Ping<->Pong cycle, events delivered per frame:";
    for (auto k : per_frame) std::cout << " " << k;
    std::cout << " (bounded: one hop per frame)\n";
    EXPECT(std::all_of(per_frame.begin(), per_frame.end(), [](std::size_t k) { return k == 1; }));

    // Unsubscribing from inside a handler is safe (index loop + alive flag).
    int once = 0;
    EventBus::Subscription self;
    self = bus.subscribe<Damaged>([&](const Damaged&) { ++once; self.reset(); });
    bus.publish(Damaged{ 1, 1 });
    bus.publish(Damaged{ 1, 1 });
    bus.dispatch();
    EXPECT(once == 1);
}
} // namespace ch10

/* ===========================================================================
 * CHAPTER 11 — integrators (stability, symplecticity) and SAT / GJK
 * ===========================================================================
 */
namespace ch11 {

struct State {
    double x, v;
};

/* Harmonic oscillator a(x) = -w^2 x: the linear test problem for every
 * integrator, since any smooth system is locally a set of such modes. */
class Integrator {
public:
    virtual ~Integrator() = default;
    virtual const char* name() const = 0;
    virtual State step(State s, double h, double w2) const = 0;
};

class ExplicitEuler final : public Integrator {
public:
    const char* name() const override { return "explicit Euler"; }
    State step(State s, double h, double w2) const override { return { s.x + h * s.v, s.v - h * w2 * s.x }; }
};

class SemiImplicitEuler final : public Integrator { // the course's integrate()
public:
    const char* name() const override { return "semi-implicit Euler"; }
    State step(State s, double h, double w2) const override
    {
        const double v = s.v - h * w2 * s.x;
        return { s.x + h * v, v };
    }
};

class VelocityVerlet final : public Integrator {
public:
    const char* name() const override { return "velocity Verlet"; }
    State step(State s, double h, double w2) const override
    {
        const double vh = s.v - 0.5 * h * w2 * s.x;
        const double x = s.x + h * vh;
        return { x, vh - 0.5 * h * w2 * x };
    }
};

class RK4 final : public Integrator {
public:
    const char* name() const override { return "RK4"; }
    State step(State s, double h, double w2) const override
    {
        auto f = [w2](State q) { return State{ q.v, -w2 * q.x }; };
        auto add = [](State a, State b, double k) { return State{ a.x + k * b.x, a.v + k * b.v }; };
        State k1 = f(s), k2 = f(add(s, k1, h / 2)), k3 = f(add(s, k2, h / 2)), k4 = f(add(s, k3, h));
        return { s.x + h / 6 * (k1.x + 2 * k2.x + 2 * k3.x + k4.x), s.v + h / 6 * (k1.v + 2 * k2.v + 2 * k3.v + k4.v) };
    }
};

double energy(State s, double w2) { return 0.5 * (s.v * s.v + w2 * s.x * s.x); }

/* Spectral radius of the one-step map, obtained by applying it to the two
 * basis vectors (the map is linear for this test problem). */
double spectral_radius(const Integrator& in, double h, double w2)
{
    State c0 = in.step({ 1, 0 }, h, w2), c1 = in.step({ 0, 1 }, h, w2);
    const double a = c0.x, b = c1.x, c = c0.v, d = c1.v;
    const double tr = a + d, det = a * d - b * c, disc = tr * tr - 4 * det;
    if (disc >= 0) return std::max(std::fabs((tr + std::sqrt(disc)) / 2), std::fabs((tr - std::sqrt(disc)) / 2));
    return std::sqrt(det); // complex pair: |lambda|^2 = det
}

/* ---- collision: SAT, Minkowski difference, GJK ---- */

class ConvexShape {
public:
    virtual ~ConvexShape() = default;
    virtual V2 support(V2 d) const = 0; // farthest point in direction d
};

class Polygon final : public ConvexShape {
public:
    explicit Polygon(std::vector<V2> pts) : pts_(std::move(pts)) {} // CCW, convex
    V2 support(V2 d) const override
    {
        return *std::max_element(pts_.begin(), pts_.end(), [d](V2 a, V2 b) { return dot(a, d) < dot(b, d); });
    }
    const std::vector<V2>& points() const { return pts_; }

private:
    std::vector<V2> pts_;
};

class Disc final : public ConvexShape {
public:
    Disc(V2 c, double r) : c_(c), r_(r) {}
    V2 support(V2 d) const override { return c_ + d * (r_ / len(d)); }
    V2 center() const { return c_; }
    double radius() const { return r_; }

private:
    V2 c_;
    double r_;
};

/* SAT for convex polygons: test every edge normal of both. Returns the
 * signed minimum overlap (negative = separated) and the MTV axis. */
std::pair<double, V2> sat(const Polygon& a, const Polygon& b)
{
    double best = 1e300;
    V2 axis{};
    for (const Polygon* p : { &a, &b }) {
        const auto& q = p->points();
        for (std::size_t i = 0; i < q.size(); ++i) {
            V2 e = q[(i + 1) % q.size()] - q[i];
            V2 n = V2{ e.y, -e.x } * (1.0 / len(e));
            double amin = 1e300, amax = -1e300, bmin = 1e300, bmax = -1e300;
            for (V2 v : a.points()) { amin = std::min(amin, dot(v, n)); amax = std::max(amax, dot(v, n)); }
            for (V2 v : b.points()) { bmin = std::min(bmin, dot(v, n)); bmax = std::max(bmax, dot(v, n)); }
            const double o = std::min(amax - bmin, bmax - amin);
            if (o < best) { best = o; axis = n; }
        }
    }
    return { best, axis };
}

/* Minkowski difference A - B as the convex hull of all pairwise differences
 * (Andrew's monotone chain), then the origin's signed depth inside it. */
std::vector<V2> hull(std::vector<V2> p)
{
    std::sort(p.begin(), p.end(), [](V2 a, V2 b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    std::vector<V2> h(2 * p.size());
    std::size_t k = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        while (k >= 2 && cross(h[k - 1] - h[k - 2], p[i] - h[k - 2]) <= 0) --k;
        h[k++] = p[i];
    }
    for (std::size_t i = p.size() - 1, t = k + 1; i-- > 0;) {
        while (k >= t && cross(h[k - 1] - h[k - 2], p[i] - h[k - 2]) <= 0) --k;
        h[k++] = p[i];
    }
    h.resize(k - 1);
    return h;
}

double origin_depth_in(const std::vector<V2>& h) // > 0 inside: distance to boundary
{
    double depth = 1e300;
    for (std::size_t i = 0; i < h.size(); ++i) {
        V2 e = h[(i + 1) % h.size()] - h[i];
        depth = std::min(depth, cross(e, V2{} - h[i]) / len(e));
    }
    return depth;
}

/* GJK: does the Minkowski difference contain the origin? Needs only
 * support functions, so it works for any pair of convex shapes. */
bool gjk(const ConvexShape& A, const ConvexShape& B, int* iterations)
{
    auto sup = [&](V2 d) { return A.support(d) - B.support(-d); };
    std::vector<V2> s{ sup({ 1, 0.3 }) };
    V2 d = -s[0];
    for (int it = 1; it <= 64; ++it) {
        *iterations = it;
        if (dot(d, d) < 1e-24) return true;
        V2 a = sup(d);
        if (dot(a, d) < 0) return false; // the support point did not pass the origin
        s.push_back(a);
        if (s.size() == 2) {
            V2 b = s[0], ab = b - a, ao = -a;
            V2 n{ -ab.y, ab.x };
            if (dot(n, ao) < 0) n = -n;
            d = n;
        } else {
            V2 c = s[0], b = s[1], ab = b - a, ac = c - a, ao = -a;
            V2 nab{ -ab.y, ab.x };
            if (dot(nab, ac) > 0) nab = -nab;
            V2 nac{ -ac.y, ac.x };
            if (dot(nac, ab) > 0) nac = -nac;
            if (dot(nab, ao) > 0) { s = { b, a }; d = nab; }
            else if (dot(nac, ao) > 0) { s = { c, a }; d = nac; }
            else return true; // origin inside the triangle
        }
    }
    return true;
}

Polygon random_polygon(std::mt19937& rng)
{
    std::uniform_real_distribution<double> u(0, 1);
    const int n = 3 + static_cast<int>(u(rng) * 5);
    const V2 c{ u(rng) * 4 - 2, u(rng) * 4 - 2 };
    const double r = 0.5 + u(rng) * 1.5;
    std::vector<double> ang;
    for (int i = 0; i < n; ++i) ang.push_back(u(rng) * 2 * std::acos(-1.0));
    std::sort(ang.begin(), ang.end());
    std::vector<V2> pts;
    for (double a : ang) pts.push_back(c + V2{ std::cos(a), std::sin(a) } * r);
    return Polygon(pts);
}

double disc_polygon_distance(const Disc& d, const Polygon& p) // exact, for checking GJK
{
    const auto& q = p.points();
    bool inside = true;
    double best = 1e300;
    for (std::size_t i = 0; i < q.size(); ++i) {
        V2 a = q[i], b = q[(i + 1) % q.size()], ab = b - a;
        if (cross(ab, d.center() - a) < 0) inside = false;
        double t = std::clamp(dot(d.center() - a, ab) / dot(ab, ab), 0.0, 1.0);
        best = std::min(best, len(d.center() - (a + ab * t)));
    }
    return inside ? -best : best;
}

void run()
{
    harness::section("Chapter 11: integrators, SAT, Minkowski difference, GJK");
    const ExplicitEuler ee;
    const SemiImplicitEuler se;
    const VelocityVerlet vv;
    const RK4 rk;
    const Integrator* all[] = { &ee, &se, &vv, &rk };
    const double w2 = 1.0, h = 0.1, e0 = 0.5;
    std::map<std::string, double> err1k, maxerr, err100k;
    std::cout << "    oscillator w=1, h=0.1: |E/E0 - 1| after 10^3 and 10^5 steps (max over run)\n";
    for (const Integrator* in : all) {
        State s{ 1, 0 };
        double mx = 0;
        for (int i = 1; i <= 100000; ++i) {
            s = in->step(s, h, w2);
            const double rel = std::fabs(energy(s, w2) / e0 - 1);
            if (i == 1000) err1k[in->name()] = rel;
            if (i <= 1000) mx = std::max(mx, rel);
            if (in == &ee && i == 1000) break; // explicit Euler has long since exploded
        }
        maxerr[in->name()] = mx;
        err100k[in->name()] = (in == &ee) ? NAN : std::fabs(energy(s, w2) / e0 - 1);
        std::cout << "      " << std::left << std::setw(20) << in->name() << std::right
                  << " 1e3: " << std::setw(9) << sci(err1k[in->name()]) << "  1e5: " << std::setw(9)
                  << (in == &ee ? std::string("--") : sci(err100k[in->name()])) << "  max(1e3) "
                  << sci(mx) << "  rho(h=0.1) " << fx(spectral_radius(*in, h, w2), 6) << "\n";
    }
    EXPECT(err1k["explicit Euler"] > 1e3);                       // (1+h^2)^1000 ~ 2e4
    EXPECT(maxerr["semi-implicit Euler"] < 0.06);                 // bounded, O(h)
    EXPECT(maxerr["velocity Verlet"] < 0.003);                    // bounded, O(h^2)
    EXPECT(err100k["RK4"] > 30 * err1k["RK4"]);                   // secular drift
    EXPECT(err100k["velocity Verlet"] < 0.003);                   // still bounded

    // The shadow Hamiltonian that semi-implicit Euler conserves exactly.
    State s{ 1, 0 };
    auto shadow = [&](State q) { return q.v * q.v + w2 * q.x * q.x - h * w2 * q.x * q.v; };
    const double h0 = shadow(s);
    double drift = 0;
    for (int i = 0; i < 100000; ++i) {
        s = se.step(s, h, w2);
        drift = std::max(drift, std::fabs(shadow(s) - h0));
    }
    std::cout << "    semi-implicit Euler: H~ = v^2 + w^2 x^2 - h w^2 x v drifts by " << sci(drift)
              << " over 10^5 steps\n";
    EXPECT(drift < 1e-10);

    std::cout << "    stability edge (semi-implicit Euler): rho(hw=1.9) = " << fx(spectral_radius(se, 1.9, 1), 6)
              << ", rho(hw=2.1) = " << fx(spectral_radius(se, 2.1, 1), 6) << "; explicit Euler rho(hw=0.01) = "
              << fx(spectral_radius(ee, 0.01, 1), 6) << "\n";
    EXPECT(std::fabs(spectral_radius(se, 1.9, 1) - 1) < 1e-12 && spectral_radius(se, 2.1, 1) > 1.5);
    EXPECT(spectral_radius(ee, 0.01, 1) > 1.0);
    const double dt60 = 1.0 / 60.0;
    std::cout << "    at 60 Hz the stiffest stable spring has w = 2/dt = " << fx(2 / dt60, 0) << " rad/s ("
              << fx(2 / dt60 / (2 * std::acos(-1.0)), 1) << " Hz)\n";

    // SAT vs Minkowski difference vs GJK on random convex polygon pairs.
    std::mt19937 rng(2024);
    int pairs = 0, hits = 0, agree_sat_mink = 0, agree_gjk = 0, depth_match = 0, max_it = 0;
    const int trials = kSanitized ? 300 : 3000;
    for (int t = 0; t < trials; ++t) {
        Polygon a = random_polygon(rng), b = random_polygon(rng);
        auto [overlap, axis] = sat(a, b);
        if (std::fabs(overlap) < 1e-6) continue; // touching: skip the measure-zero tie
        std::vector<V2> diffs;
        for (V2 p : a.points())
            for (V2 q : b.points()) diffs.push_back(p - q);
        const double depth = origin_depth_in(hull(diffs));
        int it = 0;
        const bool g = gjk(a, b, &it);
        max_it = std::max(max_it, it);
        ++pairs;
        hits += overlap > 0;
        agree_sat_mink += (overlap > 0) == (depth > 0);
        agree_gjk += (overlap > 0) == g;
        if (overlap > 0 && std::fabs(depth - overlap) < 1e-9) ++depth_match;
    }
    std::cout << "    " << pairs << " random polygon pairs (" << hits << " overlapping): SAT==Minkowski "
              << agree_sat_mink << ", SAT==GJK " << agree_gjk << ", SAT depth == origin depth in A-B "
              << depth_match << "/" << hits << ", GJK iterations <= " << max_it << "\n";
    EXPECT(agree_sat_mink == pairs && agree_gjk == pairs && depth_match == hits);

    int disc_pairs = 0, disc_agree = 0;
    for (int t = 0; t < trials; ++t) {
        Polygon p = random_polygon(rng);
        std::uniform_real_distribution<double> u(-2.5, 2.5);
        Disc d({ u(rng), u(rng) }, 0.3 + std::fabs(u(rng)) * 0.3);
        const double dist = disc_polygon_distance(d, p);
        if (std::fabs(dist - d.radius()) < 1e-6) continue;
        int it = 0;
        ++disc_pairs;
        disc_agree += gjk(d, p, &it) == (dist < d.radius());
    }
    std::cout << "    same GJK, disc vs polygon (no SAT axis list needed): " << disc_agree << "/"
              << disc_pairs << " agree with exact distance\n";
    EXPECT(disc_agree == disc_pairs);
}
} // namespace ch11

/* ===========================================================================
 * CHAPTER 12 — renderer interface: backends, decorators, Bresenham
 * ===========================================================================
 */
namespace ch12 {

class IRenderer {
public:
    virtual ~IRenderer() = default;
    virtual void put(int x, int y, char c) = 0;
    virtual int width() const = 0;
    virtual int height() const = 0;
};

class FramebufferRenderer final : public IRenderer {
public:
    FramebufferRenderer(int w, int h) : w_(w), h_(h), fb_(static_cast<std::size_t>(w * h), '.') {}
    void put(int x, int y, char c) override
    {
        if (x >= 0 && x < w_ && y >= 0 && y < h_) fb_[static_cast<std::size_t>(y * w_ + x)] = c;
    }
    int width() const override { return w_; }
    int height() const override { return h_; }
    char at(int x, int y) const { return fb_[static_cast<std::size_t>(y * w_ + x)]; }
    std::string row(int y) const { return std::string(fb_.begin() + y * w_, fb_.begin() + (y + 1) * w_); }

private:
    int w_, h_;
    std::vector<char> fb_;
};

/* Decorator: same interface, counts calls, forwards. The abstraction that
 * makes backends swappable also makes test doubles free. */
class CountingRenderer final : public IRenderer {
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void put(int x, int y, char c) override
    {
        ++calls;
        inner_.put(x, y, c);
    }
    int width() const override { return inner_.width(); }
    int height() const override { return inner_.height(); }
    long calls = 0;

private:
    IRenderer& inner_;
};

/* Bresenham: integer-only, all octants. The error term tracks
 * 2*(distance from the ideal line) scaled by 2*max(|dx|,|dy|). */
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
        if (e2 >= dy) { err += dy; x0 += sx; }
        if (e2 <= dx) { err += dx; y0 += sy; }
    }
    return px;
}

void draw_line(IRenderer& r, int x0, int y0, int x1, int y1, char c)
{
    for (auto [x, y] : line(x0, y0, x1, y1)) r.put(x, y, c);
}

void run()
{
    harness::section("Chapter 12: renderer interface, decorator, Bresenham");
    FramebufferRenderer fb(16, 6);
    CountingRenderer counting(fb);
    IRenderer& r = counting;
    draw_line(r, 0, 0, 15, 5, '*');
    draw_line(r, 0, 5, 15, 5, '=');
    draw_line(r, 20, 0, 30, 3, '#'); // entirely off-screen: clipped, still counted
    for (int y = 0; y < fb.height(); ++y) std::cout << "    " << fb.row(y) << "\n";
    std::cout << "    put() calls seen by the decorator: " << counting.calls << "\n";
    EXPECT(counting.calls == 16 + 16 + 11);

    // Exhaustive property test over all lines from the origin in a 25x25 box.
    long lines = 0, bad_count = 0, bad_dev = 0, bad_conn = 0, asym = 0;
    for (int x1 = -12; x1 <= 12; ++x1)
        for (int y1 = -12; y1 <= 12; ++y1) {
            auto px = line(0, 0, x1, y1);
            ++lines;
            const int n = std::max(std::abs(x1), std::abs(y1));
            if (static_cast<int>(px.size()) != n + 1) ++bad_count;
            for (std::size_t i = 1; i < px.size(); ++i)
                if (std::abs(px[i].first - px[i - 1].first) > 1 || std::abs(px[i].second - px[i - 1].second) > 1) ++bad_conn;
            for (auto [x, y] : px) { // deviation along the minor axis <= 1/2
                double dev = std::abs(x1) >= std::abs(y1) ? (x1 ? std::fabs(y - double(y1) * x / x1) : 0)
                                                          : std::fabs(x - double(x1) * y / y1);
                if (dev > 0.5 + 1e-12) ++bad_dev;
            }
            auto back = line(x1, y1, 0, 0);
            std::reverse(back.begin(), back.end());
            asym += (back != px);
        }
    std::cout << "    " << lines << " lines: pixel count != max(|dx|,|dy|)+1: " << bad_count
              << ", gaps: " << bad_conn << ", pixels > 0.5 from the ideal line: " << bad_dev
              << ", a->b differs from b->a: " << asym << "\n";
    EXPECT(bad_count == 0 && bad_conn == 0 && bad_dev == 0);
    EXPECT(asym > 0); // tie-breaking makes plain Bresenham direction-dependent
}
} // namespace ch12

/* ===========================================================================
 * CHAPTER 13 — A* heuristics; hysteresis in the FSM
 * ===========================================================================
 */
namespace ch13 {

struct SearchResult {
    int cost = -1;
    long expanded = 0;
};

template <typename H>
SearchResult astar(const std::vector<int>& grid, int w, int h, int sx, int sy, int gx, int gy, H heur)
{
    const int INF = 1 << 29;
    std::vector<int> g(static_cast<std::size_t>(w * h), INF);
    std::vector<char> closed(static_cast<std::size_t>(w * h), 0);
    using E = std::tuple<double, int, int>;
    std::priority_queue<E, std::vector<E>, std::greater<E>> open;
    auto idx = [w](int x, int y) { return static_cast<std::size_t>(y * w + x); };
    g[idx(sx, sy)] = 0;
    open.emplace(heur(sx, sy, gx, gy), sx, sy);
    SearchResult r;
    const int dx[4] = { 1, -1, 0, 0 }, dy[4] = { 0, 0, 1, -1 };
    while (!open.empty()) {
        auto [f, x, y] = open.top();
        open.pop();
        if (closed[idx(x, y)]) continue;
        closed[idx(x, y)] = 1;
        ++r.expanded;
        if (x == gx && y == gy) { r.cost = g[idx(x, y)]; return r; }
        for (int k = 0; k < 4; ++k) {
            int nx = x + dx[k], ny = y + dy[k];
            if (nx < 0 || ny < 0 || nx >= w || ny >= h || grid[idx(nx, ny)]) continue;
            if (g[idx(x, y)] + 1 < g[idx(nx, ny)]) {
                g[idx(nx, ny)] = g[idx(x, y)] + 1;
                open.emplace(g[idx(nx, ny)] + heur(nx, ny, gx, gy), nx, ny);
            }
        }
    }
    return r;
}

/* Guard thresholds with and without hysteresis (a Schmitt trigger). */
int count_transitions(const std::vector<double>& dist, double enter, double leave)
{
    bool chasing = false;
    int transitions = 0;
    for (double d : dist) {
        bool next = chasing ? (d < leave) : (d < enter);
        transitions += next != chasing;
        chasing = next;
    }
    return transitions;
}

void run()
{
    harness::section("Chapter 13: A* heuristics; FSM hysteresis");
    const int w = 96, h = 96;
    std::vector<int> grid(static_cast<std::size_t>(w * h));
    std::mt19937 rng(3);
    std::bernoulli_distribution wall(0.25);
    for (auto& c : grid) c = wall(rng);
    grid[0] = grid[grid.size() - 1] = 0;
    auto zero = [](int, int, int, int) { return 0.0; };
    auto manhattan = [](int x, int y, int gx, int gy) { return double(std::abs(x - gx) + std::abs(y - gy)); };
    auto weighted = [&](int x, int y, int gx, int gy) { return 2.0 * manhattan(x, y, gx, gy); };
    SearchResult rd = astar(grid, w, h, 0, 0, w - 1, h - 1, zero);
    SearchResult rm = astar(grid, w, h, 0, 0, w - 1, h - 1, manhattan);
    SearchResult rw = astar(grid, w, h, 0, 0, w - 1, h - 1, weighted);
    std::cout << "    96x96, 25% walls, corner to corner:\n"
              << "      Dijkstra (h=0)       cost " << rd.cost << ", expanded " << rd.expanded << "\n"
              << "      A* Manhattan         cost " << rm.cost << ", expanded " << rm.expanded << "\n"
              << "      weighted A* (2x)     cost " << rw.cost << ", expanded " << rw.expanded << "\n";
    EXPECT(rd.cost > 0 && rm.cost == rd.cost);
    EXPECT(rw.cost >= rd.cost && rw.cost <= 2 * rd.cost);
    EXPECT(rm.expanded < rd.expanded && rw.expanded <= rm.expanded);

    std::vector<double> dist;
    std::mt19937 nrng(5);
    std::normal_distribution<double> noise(0, 0.15);
    for (int t = 0; t < 600; ++t) dist.push_back(6.0 + 0.8 * std::sin(t * 0.02) + noise(nrng));
    const int plain = count_transitions(dist, 6.0, 6.0), hyst = count_transitions(dist, 5.5, 6.5);
    std::cout << "    player hovering near 6 m (noisy): Patrol<->Chase transitions " << plain
              << " with one threshold, " << hyst << " with enter<5.5 / leave>6.5\n";
    EXPECT(plain > 10 * std::max(1, hyst));
}
} // namespace ch13

/* ===========================================================================
 * CHAPTER 14 — false sharing and scaling
 * ===========================================================================
 */
namespace ch14 {

struct alignas(64) Packed { // 32 bytes; alignas(64) so they share ONE line rather than straddle two
    std::atomic<long> c[4];
};
struct alignas(64) Padded {
    std::atomic<long> c;
};

template <typename F>
double run_threads(int n, F f)
{
    return harness::best_ms([&] {
        std::vector<std::thread> pool;
        for (int t = 0; t < n; ++t) pool.emplace_back(f, t);
        for (auto& th : pool) th.join();
    }, 1);
}

void run()
{
    harness::section("Chapter 14: false sharing and parallel scaling");
    const long iters = kSanitized ? 200000 : 5000000;
    Packed packed{};
    Padded padded[4]{};
    const double t_packed = run_threads(4, [&](int t) {
        for (long i = 0; i < iters; ++i) packed.c[t].fetch_add(1, std::memory_order_relaxed);
    });
    const double t_padded = run_threads(4, [&](int t) {
        for (long i = 0; i < iters; ++i) padded[t].c.fetch_add(1, std::memory_order_relaxed);
    });
    const double t_packed_ls = run_threads(4, [&](int t) {
        for (long i = 0; i < iters; ++i)
            packed.c[t].store(packed.c[t].load(std::memory_order_relaxed) + 1, std::memory_order_relaxed);
    });
    std::cout << "    4 threads x " << iters << " fetch_add on private counters: same cache line "
              << fx(t_packed, 1) << " ms, padded to 64 B " << fx(t_padded, 1) << " ms ("
              << fx(t_packed / t_padded, 1) << "x)\n"
              << "    (same line with plain load+store instead of a locked add: " << fx(t_packed_ls, 1)
              << " ms — the store buffer hides most of the ping-pong)\n";
    EXPECT(packed.c[0].load() == 2 * iters && padded[3].c.load() == iters);
    if (!kSanitized) EXPECT(t_packed > 2 * t_padded);

    const std::size_t n = kSanitized ? (1u << 20) : (1u << 25);
    std::vector<int> data(n);
    for (std::size_t i = 0; i < n; ++i) data[i] = static_cast<int>(i % 100);
    const long long expect_sum = std::accumulate(data.begin(), data.end(), 0LL);
    std::cout << "    parallel sum of " << n * 4 / (1u << 20) << " MB:";
    double t1 = 0;
    for (int threads : { 1, 2, 4 }) {
        std::vector<long long> part(static_cast<std::size_t>(threads) * 8, 0); // 64 B apart
        const double ms = run_threads(threads, [&](int t) {
            const std::size_t b = n / threads * t, e = n / threads * (t + 1);
            long long s = 0;
            for (std::size_t i = b; i < e; ++i) s += data[i];
            part[static_cast<std::size_t>(t) * 8] = s;
        });
        const long long total = std::accumulate(part.begin(), part.end(), 0LL);
        EXPECT(total == expect_sum);
        if (threads == 1) t1 = ms;
        std::cout << "  " << threads << "T " << fx(ms, 2) << " ms (x" << fx(t1 / ms, 2) << ")";
    }
    std::cout << "\n";
}
} // namespace ch14

/* ===========================================================================
 * CHAPTER 15 — determinism: specified RNG streams, replay hashes, FP order
 * ===========================================================================
 */
namespace ch15 {

struct GameState {
    int player_x = 12;
    std::vector<std::pair<int, int>> asteroids;
    int dodged = 0, hits = 0;
};

std::uint64_t fnv1a(const GameState& s)
{
    std::uint64_t h = 14695981039346656037ull; // FNV-1a 64-bit offset basis, 0xcbf29ce484222325
    auto mix = [&h](std::int64_t v) {
        for (int i = 0; i < 8; ++i) {
            h ^= static_cast<std::uint64_t>((v >> (8 * i)) & 0xff);
            h *= 1099511628211ull;
        }
    };
    mix(s.player_x);
    mix(s.dodged);
    mix(s.hits);
    for (auto [x, y] : s.asteroids) { mix(x); mix(y); }
    return h;
}

/* The mini game's rules as a pure step function of (state, input, rng). */
void step(GameState& s, char key, std::size_t frame, std::mt19937& rng)
{
    const int W = 24, H = 7;
    if (key == 'a') s.player_x = std::max(0, s.player_x - 2);
    if (key == 'd') s.player_x = std::min(W - 1, s.player_x + 2);
    if (frame % 2 == 0) s.asteroids.push_back({ static_cast<int>(rng() % W), 0 }); // portable mapping
    std::vector<std::pair<int, int>> keep;
    for (auto [x, y] : s.asteroids) {
        ++y;
        if (y == H - 1 && x == s.player_x) ++s.hits;
        else if (y >= H) ++s.dodged;
        else keep.push_back({ x, y });
    }
    s.asteroids = std::move(keep);
}

std::vector<std::uint64_t> replay(const std::string& input, unsigned seed)
{
    GameState s;
    std::mt19937 rng(seed);
    std::vector<std::uint64_t> hashes;
    for (std::size_t f = 0; f < input.size(); ++f) {
        step(s, input[f], f, rng);
        hashes.push_back(fnv1a(s));
    }
    return hashes;
}

void run()
{
    harness::section("Chapter 15: determinism and replays");
    std::mt19937 def;
    for (int i = 1; i < 10000; ++i) def();
    const auto ten_thousandth = def();
    std::cout << "    default-seeded mt19937, 10000th output = " << ten_thousandth
              << " (value fixed by the C++ standard)\n";
    EXPECT(ten_thousandth == 4123659995u);

    const std::string script = "..add.dda.aa..dd.aaa.d..ad";
    auto a = replay(script, 42), b = replay(script, 42);
    std::string script2 = script;
    script2[5] = 'a';
    auto c = replay(script2, 42);
    std::size_t first_diff = 0;
    while (first_diff < c.size() && c[first_diff] == a[first_diff]) ++first_diff;
    std::cout << "    replay twice: " << script.size() << " per-frame hashes identical: "
              << (a == b ? "yes" : "no") << "; flip one input at frame 6: hashes diverge from frame "
              << first_diff + 1 << "\n";
    EXPECT(a == b && first_diff == 5);

    // Floating-point addition is not associative: reduction order matters.
    std::vector<float> xs(1 << 20);
    for (std::size_t i = 0; i < xs.size(); ++i) xs[i] = 0.1f * static_cast<float>(i % 1000);
    float serial = 0;
    double exact = 0; // the float inputs summed in double: exact to the digits printed
    for (float x : xs) serial += x, exact += x;
    float chunks[4] = { 0, 0, 0, 0 };
    for (std::size_t i = 0; i < xs.size(); ++i) chunks[i / (xs.size() / 4)] += xs[i];
    const float four_way = (chunks[0] + chunks[1]) + (chunks[2] + chunks[3]);
    std::cout << "    sum of 2^20 floats: serial " << fx(serial, 1) << ", 4-chunk " << fx(four_way, 1)
              << " (exact " << fx(exact, 1)
              << "): lockstep peers must agree on the ORDER, not just the data\n";
    EXPECT(serial != four_way);
}
} // namespace ch15

/* ===========================================================================
 * MAIN
 * ===========================================================================
 */
int main(int argc, char** argv)
{
    std::cout << "theory_examples — worked examples for THEORY.md"
              << (kSanitized ? " [ASan+UBSan build, reduced sizes]" : "") << "\n";
    ch1::run();
    ch2::run();
    ch3::run();
    ch4::run();
    ch5::run(argc > 1 ? argv[1] : nullptr);
    ch6::run();
    ch7::run();
    ch8::run();
    ch9::run();
    ch10::run();
    ch11::run();
    ch12::run();
    ch13::run();
    ch14::run();
    ch15::run();

    std::cout << "\n" << harness::g_checks - harness::g_failures << "/" << harness::g_checks
              << " checks passed\n";
    if (harness::g_failures != 0) {
        std::cout << "THEORY EXAMPLES FAILED\n";
        return EXIT_FAILURE;
    }
    std::cout << "ALL THEORY EXAMPLES PASSED\n";
    return EXIT_SUCCESS;
}
