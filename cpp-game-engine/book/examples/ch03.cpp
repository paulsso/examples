/*
 * ch03.cpp - worked examples for Chapter 3, Game Math.
 *
 * Every number quoted in book/03-game-math.md is printed here and checked
 * against an independent value (a hand computation, a second method, or a
 * known constant). The course's own Vec2, Mat3, dot, cross2d, lerp, clampf,
 * deg_to_rad and demo_game_math come from main.cpp; the double-precision
 * quaternion and SU(2) code follows theory_examples.cpp (namespace ch3).
 *
 * Build: make -C cpp-game-engine book-check CH=3
 */
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <limits>
#include <numbers>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>

#include "book_check.h"

#define main course_main
#include "../../main.cpp"
#undef main

/* ---------------------------------------------------------------------------
 * Small helpers built on the course's float Mat3 (row-major, column vectors).
 * ------------------------------------------------------------------------- */

/* A direction has w = 0: the translation column is ignored. */
static Vec2 transform_dir(const Mat3& M, Vec2 d)
{
    return { M.m[0][0] * d.x + M.m[0][1] * d.y, M.m[1][0] * d.x + M.m[1][1] * d.y };
}

/* [R t; 0 1]^-1 = [R^T  -R^T t; 0 1] for orthogonal R. */
static Mat3 rigid_inverse(const Mat3& a)
{
    Mat3 r;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) r.m[i][j] = a.m[j][i];
    r.m[0][2] = -(r.m[0][0] * a.m[0][2] + r.m[0][1] * a.m[1][2]);
    r.m[1][2] = -(r.m[1][0] * a.m[0][2] + r.m[1][1] * a.m[1][2]);
    return r;
}

/* General affine inverse: invert the 2x2 block A by its determinant. */
static Mat3 affine_inverse(const Mat3& a)
{
    const float det = a.m[0][0] * a.m[1][1] - a.m[0][1] * a.m[1][0];
    Mat3 r;
    r.m[0][0] = a.m[1][1] / det;
    r.m[0][1] = -a.m[0][1] / det;
    r.m[1][0] = -a.m[1][0] / det;
    r.m[1][1] = a.m[0][0] / det;
    r.m[0][2] = -(r.m[0][0] * a.m[0][2] + r.m[0][1] * a.m[1][2]);
    r.m[1][2] = -(r.m[1][0] * a.m[0][2] + r.m[1][1] * a.m[1][2]);
    return r;
}

static float max_abs_diff(const Mat3& a, const Mat3& b)
{
    float d = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) d = std::max(d, std::fabs(a.m[i][j] - b.m[i][j]));
    return d;
}

static bool near2(Vec2 a, Vec2 b, float tol)
{
    return std::fabs(a.x - b.x) <= tol && std::fabs(a.y - b.y) <= tol;
}

/* ---------------------------------------------------------------------------
 * Double-precision 3D rotation code, as in theory_examples.cpp (ch3).
 * ------------------------------------------------------------------------- */
namespace q3 {

struct V2 {
    double x = 0, y = 0;
};

struct Mat3d {
    double m[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };

    static Mat3d translation(V2 t)
    {
        Mat3d r;
        r.m[0][2] = t.x;
        r.m[1][2] = t.y;
        return r;
    }
    static Mat3d rotation(double a)
    {
        Mat3d r;
        r.m[0][0] = std::cos(a);
        r.m[0][1] = -std::sin(a);
        r.m[1][0] = std::sin(a);
        r.m[1][1] = std::cos(a);
        return r;
    }
    Mat3d operator*(const Mat3d& o) const
    {
        Mat3d r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                r.m[i][j] = 0;
                for (int k = 0; k < 3; ++k) r.m[i][j] += m[i][k] * o.m[k][j];
            }
        return r;
    }
    V2 apply(V2 p, double w) const
    {
        return { m[0][0] * p.x + m[0][1] * p.y + m[0][2] * w,
                 m[1][0] * p.x + m[1][1] * p.y + m[1][2] * w };
    }
    double max_abs_diff(const Mat3d& o) const
    {
        double d = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) d = std::max(d, std::fabs(m[i][j] - o.m[i][j]));
        return d;
    }
};

Mat3d rigid_inverse(const Mat3d& a)
{
    Mat3d r;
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

/* 3x3 rotation matrices for the Euler-angle examples. */
using M3 = std::array<std::array<double, 3>, 3>;
static M3 mul3(const M3& a, const M3& b)
{
    M3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) r[i][j] += a[i][k] * b[k][j];
    return r;
}
static M3 Rx(double t) { return { { { 1, 0, 0 }, { 0, std::cos(t), -std::sin(t) }, { 0, std::sin(t), std::cos(t) } } }; }
static M3 Ry(double t) { return { { { std::cos(t), 0, std::sin(t) }, { 0, 1, 0 }, { -std::sin(t), 0, std::cos(t) } } }; }
static M3 Rz(double t) { return { { { std::cos(t), -std::sin(t), 0 }, { std::sin(t), std::cos(t), 0 }, { 0, 0, 1 } } }; }
static M3 euler(double yaw, double pitch, double roll) { return mul3(Rz(yaw), mul3(Ry(pitch), Rx(roll))); }
static double mdiff3(const M3& a, const M3& b)
{
    double d = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) d = std::max(d, std::fabs(a[i][j] - b[i][j]));
    return d;
}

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
Quat neg(Quat q) { return { -q.w, -q.x, -q.y, -q.z }; }
double qnorm(Quat q) { return std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z); }
double qdist(Quat a, Quat b) { return qnorm({ a.w - b.w, a.x - b.x, a.y - b.y, a.z - b.z }); }
double qdot(Quat a, Quat b) { return a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z; }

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

/* slerp with the shortest-arc flip and a guard for nearly equal inputs
 * (theta -> 0 would make sin(t th)/sin(th) a 0/0). */
Quat slerp(Quat a, Quat b, double t, bool flip = true)
{
    double c = qdot(a, b);
    if (flip && c < 0) {
        b = neg(b);
        c = -c;
    }
    if (c > 0.9995) { // nearly parallel: normalized lerp is accurate here
        Quat q{ a.w + (b.w - a.w) * t, a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t };
        const double n = qnorm(q);
        return { q.w / n, q.x / n, q.y / n, q.z / n };
    }
    const double th = std::acos(std::max(-1.0, std::min(1.0, c)));
    const double sa = std::sin((1 - t) * th) / std::sin(th), sb = std::sin(t * th) / std::sin(th);
    return { sa * a.w + sb * b.w, sa * a.x + sb * b.x, sa * a.y + sb * b.y, sa * a.z + sb * b.z };
}

Quat nlerp(Quat a, Quat b, double t)
{
    Quat q{ a.w + (b.w - a.w) * t, a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t };
    const double n = qnorm(q);
    return { q.w / n, q.x / n, q.y / n, q.z / n };
}

/* Rotation angle between two orientations: 2 acos |a.b| (sign-blind). */
double angle_between(Quat a, Quat b)
{
    double c = std::fabs(qdot(a, b));
    return 2 * std::acos(std::min(1.0, c));
}

/* A float quaternion for the drift experiment. */
struct QuatF {
    float w = 1, x = 0, y = 0, z = 0;
};
QuatF operator*(QuatF a, QuatF b)
{
    return { a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
             a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
             a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
             a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w };
}
double qnormf(QuatF q)
{
    return std::sqrt(double(q.w) * q.w + double(q.x) * q.x + double(q.y) * q.y + double(q.z) * q.z);
}
QuatF normalize(QuatF q)
{
    const float n = std::sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
    return { q.w / n, q.x / n, q.y / n, q.z / n };
}

} // namespace q3

/* The C spelling of the same arithmetic, for comparison in Example 3.5. */
struct vec2_c {
    float x, y;
};
static vec2_c vec2_add(vec2_c a, vec2_c b) { return { a.x + b.x, a.y + b.y }; }
static vec2_c vec2_scale(vec2_c v, float s) { return { v.x * s, v.y * s }; }

static std::string yes(bool b) { return b ? "yes" : "no"; }

int main()
{
    using namespace q3;
    const double pi = std::numbers::pi;
    const float pif = std::numbers::pi_v<float>;

    /* ===================================================================== */
    example("3.1", "What kind of type Vec2 is");
    {
        std::printf("sizeof(Vec2) = %zu, alignof(Vec2) = %zu\n", sizeof(Vec2), alignof(Vec2));
        std::printf("aggregate: %s, trivially copyable: %s, standard layout: %s\n",
                    yes(std::is_aggregate_v<Vec2>).c_str(), yes(std::is_trivially_copyable_v<Vec2>).c_str(),
                    yes(std::is_standard_layout_v<Vec2>).c_str());
        std::printf("trivially default constructible: %s\n",
                    yes(std::is_trivially_default_constructible_v<Vec2>).c_str());
        Vec2 z{};
        Vec2 p{ 3.0f };
        Vec2 d; // default-initialized: the member initializers still run
        std::printf("Vec2{} = (%g, %g), Vec2{3} = (%g, %g), Vec2 d; gives (%g, %g)\n", z.x, z.y, p.x, p.y, d.x,
                    d.y);
        CHECK(sizeof(Vec2) == 2 * sizeof(float), "two floats, no padding");
        CHECK(alignof(Vec2) == alignof(float), "aligned like float");
        CHECK(std::is_aggregate_v<Vec2> && std::is_trivially_copyable_v<Vec2> && std::is_standard_layout_v<Vec2>,
              "aggregate, trivially copyable, standard layout");
        CHECK(!std::is_trivially_default_constructible_v<Vec2>, "DMIs make the default ctor non-trivial");
        CHECK(z.x == 0 && z.y == 0 && p.x == 3 && p.y == 0 && d.x == 0 && d.y == 0, "zero defaults");
    }

    /* ===================================================================== */
    example("3.2", "Length and normalization");
    {
        Vec2 dir{ 3.0f, 4.0f };
        float L = dir.length();
        Vec2 n = dir.normalized();
        std::printf("length of (3, 4) = %.2f, normalized = (%.2f, %.2f), |normalized| = %.7f\n", L, n.x, n.y,
                    n.length());
        Vec2 zn = Vec2{}.normalized();
        std::printf("Vec2{}.normalized() = (%g, %g)\n", zn.x, zn.y);
        CHECK(L == 5.0f, "sqrt(25) is exact");
        CHECK_CLOSE(n.x, 0.6, 1e-7, "3/5");
        CHECK_CLOSE(n.y, 0.8, 1e-7, "4/5");
        CHECK(std::fabs(n.length() - 1.0f) <= std::numeric_limits<float>::epsilon(), "unit within 1 ulp");
        CHECK(zn.x == 0 && zn.y == 0, "zero stays zero");
    }

    /* ===================================================================== */
    example("3.3", "The course's demo_game_math");
    {
        demo_game_math();
        Vec2 pos{ 10.0f, 5.0f };
        pos += Vec2{ 3.0f, -1.0f } * 0.5f;
        CHECK(pos.x == 11.5f && pos.y == 4.5f, "10 + 3*0.5, 5 - 0.5");
        Vec2 two = 2.0f * Vec2{ 3, 4 };
        CHECK(two.x == 6 && two.y == 8, "2 * (3,4)");
        CHECK_CLOSE(dot({ 1, 0 }, { 0.7f, 0.7f }), 0.7, 1e-7, "dot");
        CHECK_CLOSE(cross2d({ 1, 0 }, { 0.7f, 0.7f }), 0.7, 1e-7, "cross2d");
        Vec2 l = lerp({ 0, 0 }, { 10, 20 }, 0.25f);
        CHECK(l.x == 2.5f && l.y == 5.0f, "a quarter of the way");
        CHECK(clampf(15, 0, 10) == 10, "clamped to hi");
        Vec2 w = (Mat3::translation({ 100, 50 }) * Mat3::rotation(deg_to_rad(90)) * Mat3::scale({ 2, 2 }))
                     .transform_point({ 1, 0 });
        CHECK(near2(w, { 100, 52 }, 1e-4f), "scale to (2,0), rotate to (0,2), move to (100,52)");
    }

    /* ===================================================================== */
    example("3.4", "operator<< and sticky stream state");
    {
        std::cout << Vec2{ 3, 4 } << " and " << Vec2{ 0.1f, 2.5f } << "\n";
        std::ostringstream os;
        os << std::fixed << std::setprecision(2) << Vec2{ 3, 4 };
        os << " " << Vec2{ 3, 4 }; // the manipulators are still in force
        std::cout << os.str() << "\n";
        std::ostringstream plain;
        plain << Vec2{ 3, 4 } << " and " << Vec2{ 0.1f, 2.5f };
        CHECK(plain.str() == "(3, 4) and (0.1, 2.5)", "default float formatting");
        CHECK(os.str() == "(3.00, 4.00) (3.00, 4.00)", "fixed persists across insertions");
    }

    /* ===================================================================== */
    example("3.5", "Value semantics and the C spelling");
    {
        Vec2 a{ 1, 2 };
        Vec2 b = a;              // an independent copy
        (b += { 1, 1 }) += { 1, 1 }; // += returns Vec2&, so it chains
        std::cout << "a = " << a << ", b = " << b << "\n";
        vec2_c pc{ 10, 5 };
        pc = vec2_add(pc, vec2_scale({ 3, -1 }, 0.5f));
        Vec2 pv{ 10, 5 };
        pv += Vec2{ 3, -1 } * 0.5f;
        std::printf("C: (%g, %g)  C++: (%g, %g)  sizeof %zu vs %zu\n", pc.x, pc.y, pv.x, pv.y, sizeof(vec2_c),
                    sizeof(Vec2));
        CHECK(a.x == 1 && a.y == 2, "copy is independent");
        CHECK(b.x == 3 && b.y == 4, "two chained +=");
        CHECK(pc.x == pv.x && pc.y == pv.y, "same arithmetic, same result");
        CHECK(sizeof(vec2_c) == sizeof(Vec2), "same layout as the C struct");
    }

    /* ===================================================================== */
    example("3.6", "Is the enemy in front?");
    {
        Vec2 facing{ 1, 0 }, to_enemy{ 0.7f, 0.7f }, behind{ -0.5f, 0.2f };
        float d = dot(facing, to_enemy);
        float c = dot(facing, to_enemy.normalized());
        float deg = std::acos(c) * 180.0f / pif;
        std::printf("dot = %.2f, |to_enemy| = %.4f, cos = %.4f, angle = %.1f deg\n", d, to_enemy.length(), c, deg);
        float cone = std::cos(deg_to_rad(30)); // half-angle of a 60-degree view cone
        std::printf("inside a 60 deg view cone (cos > %.4f)? %s; behind enemy: dot = %.2f\n", cone,
                    yes(c > cone).c_str(), dot(facing, behind));
        CHECK_CLOSE(d, 0.7, 1e-7, "dot");
        CHECK_CLOSE(to_enemy.length(), 0.7 * std::sqrt(2.0), 1e-6, "0.7 sqrt 2");
        CHECK_CLOSE(c, std::sqrt(0.5), 1e-6, "cos 45");
        CHECK_CLOSE(deg, 45.0, 1e-4, "45 degrees");
        CHECK_CLOSE(cone, std::sqrt(3.0) / 2, 1e-6, "cos 30");
        CHECK(!(c > cone), "45 deg is outside a 30 deg half-cone");
        CHECK_CLOSE(dot(facing, behind), -0.5, 1e-7, "behind");
    }

    /* ===================================================================== */
    example("3.7", "Left or right, and the area of a triangle");
    {
        Vec2 facing{ 1, 0 };
        float left = cross2d(facing, { 0.7f, 0.7f }), right = cross2d(facing, { 0.7f, -0.7f });
        Vec2 a{ 0, 0 }, b{ 4, 0 }, c{ 0, 3 };
        float area = 0.5f * cross2d(b - a, c - a), area_cw = 0.5f * cross2d(c - a, b - a);
        std::printf("cross2d: (0.7, 0.7) -> %.2f, (0.7, -0.7) -> %.2f\n", left, right);
        std::printf("triangle (0,0),(4,0),(0,3): signed area %.1f counter-clockwise, %.1f clockwise\n", area,
                    area_cw);
        CHECK_CLOSE(left, 0.7, 1e-7, "left");
        CHECK_CLOSE(right, -0.7, 1e-7, "right");
        CHECK(area == 6.0f && area_cw == -6.0f, "4*3/2 = 6");
    }

    /* ===================================================================== */
    example("3.8", "Flipping y flips the sign");
    {
        auto flip = [](Vec2 v) { return Vec2{ v.x, -v.y }; };
        Vec2 a{ 1, 0 }, b{ 0.7f, 0.7f };
        std::printf("y-up:   dot %.2f, cross2d %+.2f\n", dot(a, b), cross2d(a, b));
        std::printf("y-down: dot %.2f, cross2d %+.2f\n", dot(flip(a), flip(b)), cross2d(flip(a), flip(b)));
        CHECK(dot(flip(a), flip(b)) == dot(a, b), "dot is unchanged by a reflection");
        CHECK(cross2d(flip(a), flip(b)) == -cross2d(a, b), "cross2d changes sign");
        Vec2 dragon{ 10, 10 };
        dragon += Vec2{ 0.0f, -2.0f } * 1.0f; // Chapter 5: "dragons fly upward" (screen, y down)
        Vec2 fall{ 0, 0 };
        fall += Vec2{ 0.0f, -units::GRAVITY } * 1.0f; // Chapter 11: gravity (physics, y up)
        std::printf("dragon after 1 s: (%g, %g); gravity velocity after 1 s: (%g, %g)\n", dragon.x, dragon.y, fall.x,
                    fall.y);
        CHECK(dragon.y == 8 && fall.y == -9.81f, "both move to smaller y");
    }

    /* ===================================================================== */
    example("3.9", "Two ways to lerp");
    {
        Vec2 l = lerp({ 0, 0 }, { 10, 20 }, 0.25f);
        float a = 1.0f, b = 1e-8f, t = 1.0f;
        float course = lerp({ a, 0 }, { b, 0 }, t).x;
        float two_products = (1 - t) * a + t * b;
        float standard = std::lerp(a, b, t);
        std::printf("lerp((0,0),(10,20),0.25) = (%.2f, %.2f)\n", l.x, l.y);
        std::printf("a = 1, b = 1e-8, t = 1: a + (b - a)t = %g, (1 - t)a + tb = %g, std::lerp = %g\n", course,
                    two_products, standard);
        CHECK(l.x == 2.5f && l.y == 5.0f, "quarter");
        CHECK(b - a == -1.0f, "1e-8 - 1 rounds to -1 in float");
        CHECK(course == 0.0f, "course form misses b at t = 1");
        CHECK(two_products == b && standard == b, "both are exact at t = 1");
    }

    /* ===================================================================== */
    example("3.10", "clampf at the edges");
    {
        const float nan = std::numeric_limits<float>::quiet_NaN();
        std::printf("clampf(15, 0, 10) = %g, clampf(-3, 0, 10) = %g, clampf(7.5, 0, 10) = %g\n", clampf(15, 0, 10),
                    clampf(-3, 0, 10), clampf(7.5f, 0, 10));
        std::printf("clampf(NaN, 0, 10) = %g, clampf(5, 10, 0) = %g\n", clampf(nan, 0, 10), clampf(5, 10, 0));
        CHECK(clampf(15, 0, 10) == 10 && clampf(-3, 0, 10) == 0 && clampf(7.5f, 0, 10) == 7.5f, "in range");
        CHECK(clampf(nan, 0, 10) == 0, "min(NaN, 10) is NaN, max(0, NaN) is 0");
        CHECK(clampf(5, 10, 0) == 10, "reversed bounds: lo wins");
    }

    /* ===================================================================== */
    example("3.11", "Ninety degrees in float");
    {
        float r = deg_to_rad(90.0f);
        std::printf("deg_to_rad(90) = %.8f, pi_v<float>/2 = %.8f, equal: %s\n", r, pif / 2, yes(r == pif / 2).c_str());
        std::printf("cos = %.6e, sin = %.6f\n", std::cos(r), std::sin(r));
        CHECK(r == pif / 2, "same float");
        CHECK(3.14159265358979f == pif, "the course literal rounds to pi_v<float>");
        CHECK_CLOSE(std::cos(r), std::cos(double(r)), 1e-12, "cos of the float pi/2");
        CHECK_CLOSE(std::cos(double(r)), pi / 2 - double(r), 1e-15, "cos(pi/2 - e) ~ e: the rounding error");
        CHECK(std::sin(r) == 1.0f, "sin rounds to 1");
    }

    /* ===================================================================== */
    example("3.12", "Points and directions");
    {
        const Mat3 M = Mat3::translation({ 100, 50 }) * Mat3::rotation(pif / 2);
        Vec2 p = M.transform_point({ 1, 0 }), d = transform_dir(M, { 1, 0 });
        const Mat3d W = Mat3d::translation({ 100, 50 }) * Mat3d::rotation(pi / 2);
        V2 pd = W.apply({ 1, 0 }, 1), dd = W.apply({ 1, 0 }, 0);
        std::printf("double: T*R maps point (1,0,1) -> (%.2f, %.2f), direction (1,0,0) -> (%.2f, %.2f)\n", pd.x,
                    pd.y, dd.x, dd.y);
        std::printf("float:  T*R maps point (1,0,1) -> (%.2f, %.2f), direction (1,0,0) -> (%.2f, %.2f)\n", p.x, p.y,
                    d.x, d.y);
        std::printf("cos(pi/2) = %.3e in double, %.3e in float\n", std::cos(pi / 2), double(std::cos(pif / 2)));
        Vec2 P{ 3, 7 }, Q{ 1, 2 };
        Vec2 diff_then = transform_dir(M, P - Q), then_diff = M.transform_point(P) - M.transform_point(Q);
        std::printf("M(P) - M(Q) = (%.2f, %.2f), M applied to P - Q as a direction = (%.2f, %.2f)\n", then_diff.x,
                    then_diff.y, diff_then.x, diff_then.y);
        CHECK(near2(p, { 100, 51 }, 1e-4f), "point");
        CHECK(near2(d, { 0, 1 }, 1e-6f), "direction ignores translation");
        CHECK(near2(diff_then, { -5, 2 }, 1e-5f) && near2(then_diff, diff_then, 1e-4f), "difference of points");
        CHECK(std::cos(pi / 2) > 0 && std::cos(pif / 2) < 0, "double pi rounds down, float pi rounds up");
        CHECK(double(pif) > pi && std::numbers::pi_v<double> < 3.14159265358979323846L, "roundings of pi");
        CHECK(std::fabs(pd.x - 100) < 1e-12 && std::fabs(pd.y - 51) < 1e-12, "double point");
        CHECK(std::fabs(dd.x) < 1e-12 && std::fabs(dd.y - 1) < 1e-12, "double direction");
    }

    /* ===================================================================== */
    example("3.13", "Inside Mat3");
    {
        const Mat3 world = Mat3::translation({ 100, 50 }) * Mat3::rotation(deg_to_rad(90)) * Mat3::scale({ 2, 2 });
        std::printf("sizeof(Mat3) = %zu, aggregate: %s, trivially copyable: %s\n", sizeof(Mat3),
                    yes(std::is_aggregate_v<Mat3>).c_str(), yes(std::is_trivially_copyable_v<Mat3>).c_str());
        for (int i = 0; i < 3; ++i)
            std::printf("[ %7.2f %7.2f %7.2f ]\n", world.m[i][0], world.m[i][1], world.m[i][2]);
        std::printf("m[0][0] = %.3e\n", world.m[0][0]);
        CHECK(sizeof(Mat3) == 9 * sizeof(float), "nine floats");
        CHECK(std::is_aggregate_v<Mat3> && std::is_trivially_copyable_v<Mat3>, "aggregate");
        CHECK(world.m[0][2] == 100 && world.m[1][2] == 50 && world.m[2][2] == 1, "translation column");
        CHECK(world.m[0][1] == -2 && world.m[1][0] == 2, "2 sin 90");
        CHECK(world.m[0][0] < 0 && world.m[0][0] == 2 * std::cos(deg_to_rad(90)), "2 cos(float pi/2) < 0");
    }

    /* ===================================================================== */
    example("3.14", "T*R*S versus S*R*T");
    {
        const Mat3 T = Mat3::translation({ 100, 50 }), R = Mat3::rotation(deg_to_rad(90)), S = Mat3::scale({ 2, 2 });
        Vec2 trs = (T * R * S).transform_point({ 1, 0 }), srt = (S * R * T).transform_point({ 1, 0 });
        Vec2 seq = T.transform_point(R.transform_point(S.transform_point({ 1, 0 })));
        std::printf("T*R*S: (1,0) -> (%.2f, %.2f)\n", trs.x, trs.y);
        std::printf("S*R*T: (1,0) -> (%.2f, %.2f)\n", srt.x, srt.y);
        std::printf("one at a time, S then R then T: (%.2f, %.2f)\n", seq.x, seq.y);
        CHECK(near2(trs, { 100, 52 }, 1e-4f), "scale first");
        CHECK(near2(srt, { -100, 202 }, 1e-4f), "translate first: (101,50) -> (-50,101) -> (-100,202)");
        CHECK(near2(seq, trs, 1e-4f), "associativity");
    }

    /* ===================================================================== */
    example("3.15", "Rotations commute, affine maps do not");
    {
        const Mat3 T = Mat3::translation({ 1, 0 }), R = Mat3::rotation(pif / 2);
        float tr_rt = max_abs_diff(T * R, R * T);
        float rot = max_abs_diff(Mat3::rotation(0.3f) * Mat3::rotation(0.4f), Mat3::rotation(0.7f));
        std::complex<double> z = std::polar(1.0, 0.3) * std::polar(1.0, 0.4);
        double zc = std::abs(z - std::polar(1.0, 0.7));
        std::printf("|T*R - R*T|_max = %.2f\n", tr_rt);
        std::printf("|R(0.3)R(0.4) - R(0.7)|_max = %.1e (float), |e^0.3i e^0.4i - e^0.7i| = %.1e (double)\n", rot,
                    zc);
        CHECK_CLOSE(tr_rt, 1.0, 1e-6, "translations (1,0) vs (0,1)");
        CHECK(rot < 1e-6f, "R(a)R(b) = R(a+b) up to float rounding");
        CHECK(zc < 1e-15, "complex multiplication adds angles");
    }

    /* ===================================================================== */
    example("3.16", "A turret on a tank");
    {
        const Mat3 tank = Mat3::translation({ 10, 5 }) * Mat3::rotation(deg_to_rad(90));
        const Mat3 turret_local = Mat3::translation({ 2, 0 }) * Mat3::rotation(deg_to_rad(45));
        const Mat3 turret_world = tank * turret_local;
        Vec2 tip = turret_world.transform_point({ 1, 0 }), aim = transform_dir(turret_world, { 1, 0 });
        std::printf("barrel tip at (%.2f, %.2f), aiming (%.2f, %.2f)\n", tip.x, tip.y, aim.x, aim.y);
        const double h = std::sqrt(0.5);
        CHECK(near2(tip, { float(10 - h), float(7 + h) }, 1e-5f), "(10 - sin45, 5 + 2 + cos45)");
        CHECK(near2(aim, { float(-h), float(h) }, 1e-6f), "aiming at 135 degrees");
    }

    /* ===================================================================== */
    example("3.17", "M times its rigid inverse");
    {
        const Mat3d Md = Mat3d::translation({ 100, 50 }) * Mat3d::rotation(pi / 2);
        double resid_d = (Md * q3::rigid_inverse(Md)).max_abs_diff(Mat3d{});
        const Mat3 Mf = Mat3::translation({ 100, 50 }) * Mat3::rotation(pif / 2);
        float resid_f = max_abs_diff(Mf * ::rigid_inverse(Mf), Mat3{});
        std::mt19937 rng(3);
        std::uniform_real_distribution<double> U(-100, 100);
        double worst = 0;
        for (int k = 0; k < 1000; ++k) {
            const double tx = U(rng), ty = U(rng), ang = U(rng);
            const Mat3d M = Mat3d::translation({ tx, ty }) * Mat3d::rotation(ang);
            worst = std::max(worst, (M * q3::rigid_inverse(M)).max_abs_diff(Mat3d{}));
        }
        std::printf("|M * rigid_inverse(M) - I|_max = %.2e (double), %.2e (float)\n", resid_d, resid_f);
        std::printf("1000 random rigid transforms (double): worst %.2e\n", worst);
        CHECK(resid_d < 1e-12 && resid_f < 1e-5f, "identity up to rounding");
        CHECK(worst < 1e-12, "random rigid transforms");
    }

    /* ===================================================================== */
    example("3.18", "World to view");
    {
        const Mat3 camera = Mat3::translation({ 100, 50 }) * Mat3::rotation(deg_to_rad(90));
        const Mat3 view = ::rigid_inverse(camera);
        Vec2 a = view.transform_point({ 100, 51 }), b = view.transform_point({ 90, 50 });
        std::printf("camera at (100,50) facing +y: world (100,51) -> view (%.2f, %.2f), world (90,50) -> view (%.2f, "
                    "%.2f)\n",
                    a.x, a.y, b.x, b.y);
        CHECK(near2(a, { 1, 0 }, 1e-5f), "one unit straight ahead");
        CHECK(near2(b, { 0, 10 }, 1e-5f), "R^T (-10, 0) = (0, 10)");
        CHECK(near2(camera.transform_point(b), { 90, 50 }, 1e-4f), "round trip");
    }

    /* ===================================================================== */
    example("3.19", "The shortcut needs an orthogonal R");
    {
        const Mat3 M = Mat3::translation({ 5, 0 }) * Mat3::rotation(deg_to_rad(90)) * Mat3::scale({ 2, 2 });
        float wrong = max_abs_diff(M * ::rigid_inverse(M), Mat3{});
        float right = max_abs_diff(M * affine_inverse(M), Mat3{});
        std::printf("with scale 2: rigid_inverse residual %.2f, affine_inverse residual %.1e\n", wrong, right);
        const Mat3 P = M * ::rigid_inverse(M);
        std::printf("M * rigid_inverse(M): diagonal %.2f %.2f, translation (%.2f, %.2f)\n", P.m[0][0], P.m[1][1],
                    P.m[0][2], P.m[1][2]);
        CHECK_CLOSE(P.m[0][0], 4.0, 1e-6, "(2R)(2R)^T = 4I");
        CHECK(near2({ P.m[0][2], P.m[1][2] }, { -15, 0 }, 1e-4f), "-4t + t = -3t");
        CHECK_CLOSE(wrong, 15.0, 1e-5, "the translation error 3|t| dominates");
        CHECK(right < 1e-6f, "the general inverse works");
    }

    /* ===================================================================== */
    example("3.20", "Two Euler triples, one rotation");
    {
        const double deg = pi / 180;
        M3 e1 = euler(30 * deg, 90 * deg, 10 * deg), e2 = euler(50 * deg, 90 * deg, 30 * deg);
        M3 f1 = euler(30 * deg, 0, 10 * deg), f2 = euler(50 * deg, 0, 30 * deg);
        std::printf("pitch 90: |E(30,90,10) - E(50,90,30)|_max = %.1e\n", mdiff3(e1, e2));
        std::printf("pitch  0: |E(30, 0,10) - E(50, 0,30)|_max = %.3f\n", mdiff3(f1, f2));
        CHECK(mdiff3(e1, e2) < 1e-15, "only roll - yaw matters at pitch 90");
        CHECK(mdiff3(f1, f2) > 0.3, "away from the singularity the triples differ");
        // Closed form: row 0 of E(a, 90, b) is (0, sin(b - a), cos(b - a)).
        CHECK_CLOSE(e1[0][1], std::sin(-20 * deg), 1e-15, "sin(b - a)");
        CHECK_CLOSE(e1[0][2], std::cos(-20 * deg), 1e-15, "cos(b - a)");
    }

    /* ===================================================================== */
    example("3.21", "Hamilton's rules");
    {
        const Quat I{ 0, 1, 0, 0 }, J{ 0, 0, 1, 0 }, K{ 0, 0, 0, 1 }, minus1{ -1, 0, 0, 0 };
        Quat ij = I * J, ji = J * I;
        std::printf("i*i = %g, j*j = %g, k*k = %g, i*j*k = %g (real parts; vector parts 0)\n", (I * I).w, (J * J).w,
                    (K * K).w, (I * J * K).w);
        std::printf("i*j = %+gk, j*i = %+gk\n", ij.z, ji.z);
        std::mt19937 rng(11);
        std::normal_distribution<double> g(0, 1);
        double worst = 0;
        for (int t = 0; t < 1000; ++t) {
            Quat p, q;
            p.w = g(rng), p.x = g(rng), p.y = g(rng), p.z = g(rng);
            q.w = g(rng), q.x = g(rng), q.y = g(rng), q.z = g(rng);
            worst = std::max(worst, std::fabs(qnorm(p * q) / (qnorm(p) * qnorm(q)) - 1));
        }
        std::printf("1000 random pairs: | |pq| / (|p||q|) - 1 | <= %.1e\n", worst);
        CHECK(qdist(I * I, minus1) == 0 && qdist(J * J, minus1) == 0 && qdist(K * K, minus1) == 0 &&
                  qdist(I * J * K, minus1) == 0,
              "i^2 = j^2 = k^2 = ijk = -1 exactly");
        CHECK(qdist(ij, K) == 0 && qdist(ji, neg(K)) == 0, "ij = k, ji = -k");
        CHECK(worst < 1e-14, "the norm is multiplicative");
    }

    /* ===================================================================== */
    // The random-pair loop of THEORY.md, verbatim (same RNG, same draws).
    double worst_rot = 0, worst_hom = 0, worst_unit = 0, worst_unitary = 0;
    {
        std::mt19937 rng(7);
        std::normal_distribution<double> g(0, 1);
        for (int t = 0; t < 1000; ++t) {
            Quat a = axis_angle({ g(rng), g(rng), g(rng) }, g(rng) * 2);
            Quat b = axis_angle({ g(rng), g(rng), g(rng) }, g(rng) * 2);
            V3 v{ g(rng), g(rng), g(rng) };
            worst_rot = std::max(worst_rot, norm3(rotate(b * a, v) - rotate(b, rotate(a, v))));
            worst_hom = std::max(worst_hom, mdist(su2(a * b), mul(su2(a), su2(b))));
            M2 u = su2(a);
            C det = u[0] * u[3] - u[1] * u[2];
            worst_unit = std::max(worst_unit, std::abs(det - C(1)));
            M2 uh{ std::conj(u[0]), std::conj(u[2]), std::conj(u[1]), std::conj(u[3]) };
            worst_unitary = std::max(worst_unitary, mdist(mul(u, uh), M2{ C(1), C(0), C(0), C(1) }));
        }
    }

    example("3.22", "Rotation by conjugation");
    {
        Quat q = axis_angle({ 0, 0, 1 }, pi / 2);
        V3 r = rotate(q, { 1, 0, 0 });
        std::printf("q = (%.4f, 0, 0, %.4f) rotates (1,0,0) to (%.3f, %.3f, %.3f)\n", q.w, q.z, r.x, r.y, r.z);
        std::printf("1000 random pairs: |R(ba)v - R(b)R(a)v| <= %.2e\n", worst_rot);
        CHECK_CLOSE(q.w, std::sqrt(0.5), 1e-15, "cos 45");
        CHECK_CLOSE(q.z, std::sqrt(0.5), 1e-15, "sin 45");
        CHECK(norm3(r - V3{ 0, 1, 0 }) < 1e-15, "x goes to y");
        CHECK(worst_rot < 1e-12, "composition is the product");
    }

    /* ===================================================================== */
    example("3.23", "Unit quaternions are SU(2)");
    {
        M2 uk = su2({ 0, 0, 0, 1 });
        std::printf("U(k) = [ %+.0fi  %g ; %g  %+.0fi ]\n", uk[0].imag(), std::abs(uk[1]), std::abs(uk[2]),
                    uk[3].imag());
        std::printf("1000 random pairs: |U(ab) - U(a)U(b)| <= %.2e, |det U - 1| <= %.2e, |U U^H - I| <= %.2e\n",
                    worst_hom, worst_unit, worst_unitary);
        CHECK(uk[0] == C(0, -1) && uk[1] == C(0) && uk[2] == C(0) && uk[3] == C(0, 1), "U(k) = -i sigma_z");
        CHECK(worst_hom < 1e-12 && worst_unit < 1e-12 && worst_unitary < 1e-12, "homomorphism into SU(2)");
    }

    /* ===================================================================== */
    example("3.24", "Turning by 2pi and 4pi");
    {
        const V3 axis{ 0, 0, 1 };
        const Quat q2pi = axis_angle(axis, 2 * pi), q4pi = axis_angle(axis, 4 * pi);
        const V3 v{ 1, 2, 3 };
        std::printf("rotate by 2pi about z: q = (%.3f, %.3fk), vector moved by %.2e; by 4pi: q = (%.3f, %.3fk)\n",
                    q2pi.w, q2pi.z, norm3(rotate(q2pi, v) - v), q4pi.w, q4pi.z);
        CHECK(qdist(q2pi, { -1, 0, 0, 0 }) < 1e-12 && qdist(q4pi, Quat{}) < 1e-12, "-1 then +1");
        CHECK(norm3(rotate(q2pi, v) - v) < 1e-12, "vectors return");
    }

    /* ===================================================================== */
    example("3.25", "Commuting rotations, anticommuting spinors");
    {
        const Quat rx = axis_angle({ 1, 0, 0 }, pi), ry = axis_angle({ 0, 1, 0 }, pi);
        const Quat xy = ry * rx, yx = rx * ry;
        const V3 v{ 1, 2, 3 };
        V3 a = rotate(xy, v), b = rotate(yx, v);
        std::printf("R_y(pi)R_x(pi) = %.3fk, R_x(pi)R_y(pi) = %.3fk: same SO(3) rotation, spinors differ by a sign\n",
                    xy.z, yx.z);
        std::printf("both send (1,2,3) to (%.3f, %.3f, %.3f)\n", a.x, a.y, a.z);
        CHECK(std::fabs(xy.z + 1) < 1e-12 && std::fabs(yx.z - 1) < 1e-12, "ji = -k, ij = k");
        CHECK(norm3(a - b) < 1e-12 && norm3(a - V3{ -1, -2, 3 }) < 1e-12, "rotation by pi about z");
    }

    /* ===================================================================== */
    example("3.26", "Antipodal quaternions, one rotation");
    {
        const V3 n{ 1, 2, 2 }, m{ -1, -2, -2 }, v{ 0.5, -1, 2 };
        Quat q = axis_angle(n, 1.0), q2 = axis_angle(m, 2 * pi - 1.0);
        Quat h = axis_angle(n, pi), h2 = axis_angle(m, pi);
        std::printf("q(n, 1) = (%.4f, %.4f, %.4f, %.4f)\n", q.w, q.x, q.y, q.z);
        std::printf("q(-n, 2pi - 1) = (%.4f, %.4f, %.4f, %.4f)\n", q2.w, q2.x, q2.y, q2.z);
        std::printf("|q + q'| = %.1e, rotated vectors differ by %.1e; pi about n and -n: %.1e\n",
                    qdist(q, neg(q2)), norm3(rotate(q, v) - rotate(q2, v)), norm3(rotate(h, v) - rotate(h2, v)));
        CHECK(qdist(q, neg(q2)) < 1e-15, "q' = -q");
        CHECK(norm3(rotate(q, v) - rotate(q2, v)) < 1e-14, "same rotation");
        CHECK(norm3(rotate(h, v) - rotate(h2, v)) < 1e-14 && qdist(h, neg(h2)) < 1e-15, "antipodes of the pi-ball");
        CHECK_CLOSE(q.w, std::cos(0.5), 1e-15, "cos(1/2)");
        CHECK_CLOSE(q.x, std::sin(0.5) / 3, 1e-15, "sin(1/2) / 3");
    }

    /* ===================================================================== */
    example("3.27", "slerp against nlerp");
    {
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
        std::printf("2.5 rad in 10 steps: slerp step %.4f..%.4f rad, nlerp step %.4f..%.4f rad\n", smin, smax, nmin,
                    nmax);
        std::printf("nlerp fastest / slowest = %.2f\n", nmax / nmin);
        // Closed form: nlerp's rotation angle at t is 2 atan(t sin W / (1 - t + t cos W)), W = 1.25.
        const double W = 1.25;
        auto ang = [&](double t) { return 2 * std::atan2(t * std::sin(W), 1 - t + t * std::cos(W)); };
        CHECK(smax - smin < 1e-12 && std::fabs(smax - 0.25) < 1e-12, "constant 0.25 rad");
        CHECK_CLOSE(nmax, ang(0.6) - ang(0.5), 1e-12, "fastest steps are the two middle ones");
        CHECK_CLOSE(nmin, ang(0.1) - ang(0.0), 1e-12, "slowest at the ends");
        CHECK_CLOSE(nmax / nmin, 1.41, 0.005, "ratio");
    }

    /* ===================================================================== */
    example("3.28", "The short way round");
    {
        const Quat a = Quat{}, b = neg(axis_angle({ 0, 1, 0 }, 0.5)); // -q: same rotation, other hemisphere
        double with = 0, without = 0;
        for (int k = 0; k < 100; ++k) {
            with += angle_between(slerp(a, b, k / 100.0), slerp(a, b, (k + 1) / 100.0));
            without += angle_between(slerp(a, b, k / 100.0, false), slerp(a, b, (k + 1) / 100.0, false));
        }
        std::printf("a.b = %.4f; rotation swept with the flip %.4f rad, without it %.4f rad\n", qdot(a, b), with,
                    without);
        CHECK_CLOSE(qdot(a, b), -std::cos(0.25), 1e-15, "negative dot");
        CHECK_CLOSE(with, 0.5, 1e-9, "short arc");
        CHECK_CLOSE(without, 2 * pi - 0.5, 1e-9, "long way round");
    }

    /* ===================================================================== */
    example("3.29", "Drift off the unit sphere in float");
    {
        const float s = std::sin(0.005f), c = std::cos(0.005f);
        const float k = 1.0f / std::sqrt(14.0f);
        const QuatF dq{ c, 1 * k * s, 2 * k * s, 3 * k * s };
        QuatF q, qn;
        const int N = 1000000;
        double drift_max = 0, renorm_max = 0;
        for (int i = 0; i < N; ++i) {
            q = q * dq;
            qn = normalize(qn * dq);
            drift_max = std::max(drift_max, std::fabs(qnormf(q) - 1));
            renorm_max = std::max(renorm_max, std::fabs(qnormf(qn) - 1));
        }
        const double u = std::numeric_limits<float>::epsilon() / 2;
        std::printf("after %d products: | |q| - 1 | = %.2e (max %.2e); renormalized every step: max %.2e\n", N,
                    std::fabs(qnormf(q) - 1), drift_max, renorm_max);
        std::printf("unit roundoff u = %.2e; sqrt(N) u = %.2e, N u = %.2e\n", u, std::sqrt(double(N)) * u, N * u);
        CHECK(drift_max > 100 * u, "the drift is far above one rounding");
        CHECK(drift_max < N * u, "but below the worst-case linear bound");
        CHECK(renorm_max < 2 * u * 4, "renormalizing keeps it at the rounding level");
        CHECK_CLOSE(u * 1e8, 5.96, 1e-3, "2^-24");
        CHECK_CLOSE(renorm_max / u, 2.0, 0.1, "about 2u");
        const double drift = std::fabs(qnormf(q) - 1);
        CHECK(drift == drift_max, "the drift only grows");
        CHECK(drift / (std::sqrt(double(N)) * u) > 270 && drift / (std::sqrt(double(N)) * u) < 290, "~280x sqrt(N) u");
        CHECK_CLOSE(drift / (N * u), 0.28, 0.02, "0.28 of N u");
        CHECK_CLOSE(N / 60.0 / 3600.0, 4.6, 0.01, "10^6 frames at 60 Hz");
        CHECK_CLOSE(std::fabs(qnormf(q) * qnormf(q) - 1) * 100, 3.4, 0.05, "|q|^2 off by 3.4%");
        // Exercise 3.23
        CHECK_CLOSE(drift / N * 1e8, 1.69, 0.005, "per-product drift");
        CHECK(int(1e-5 / u) == 167 && std::lround(1e-5 / (drift / N)) / 10 == 59, "167 and ~600 products");
    }

    /* ===================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        // 3.2: underflow in length()
        Vec2 tiny{ 1e-30f, 1e-30f };
        std::printf("3.2: |(1e-30,1e-30)| naive %g, hypot %g\n", tiny.length(), std::hypot(tiny.x, tiny.y));
        CHECK(tiny.length() == 0.0f, "x*x underflows to 0");
        CHECK_CLOSE(std::hypot(tiny.x, tiny.y) * 1e30, std::sqrt(2.0), 1e-6, "hypot avoids it");
        CHECK_CLOSE(std::numeric_limits<float>::denorm_min() * 1e45, 1.4, 0.01, "smallest float 1.4e-45");
        CHECK_CLOSE(std::sqrt(double(std::numeric_limits<float>::max())) / 1e19, 1.84, 0.01, "overflow above 1.8e19");
        Vec2 tn = tiny.normalized();
        CHECK(tn.x == 0 && tn.y == 0, "normalized returns zero");

        // 3.5: (a += a) += a
        Vec2 a{ 1, 2 };
        (a += a) += a;
        std::printf("3.5: (a += a) += a gives (%g, %g)\n", a.x, a.y);
        CHECK(a.x == 3 && a.y == 6, "(3, 6): the right operand is sequenced first");

        // 3.6: angle to (-0.5, 0.2)
        Vec2 e{ -0.5f, 0.2f };
        double ang = std::acos(double(dot({ 1, 0 }, e.normalized()))) * 180 / pi;
        std::printf("3.6: angle %.1f deg, |e| = %.4f\n", ang, e.length());
        CHECK_CLOSE(ang, 158.2, 0.0005, "158.2 degrees");
        CHECK_CLOSE(e.length(), 0.5385, 1e-4, "|e|");

        // 3.7: point in triangle
        auto inside = [](Vec2 p, Vec2 A, Vec2 B, Vec2 Cc) {
            return cross2d(B - A, p - A) >= 0 && cross2d(Cc - B, p - B) >= 0 && cross2d(A - Cc, p - Cc) >= 0;
        };
        CHECK(inside({ 1, 1 }, { 0, 0 }, { 4, 0 }, { 0, 3 }) && !inside({ 3, 3 }, { 0, 0 }, { 4, 0 }, { 0, 3 }),
              "point in triangle");

        // 3.9: reversed bounds
        bool all10 = true;
        for (float v : { -100.0f, 0.0f, 5.0f, 10.0f, 100.0f }) all10 = all10 && clampf(v, 10, 0) == 10;
        CHECK(all10, "clampf(v, 10, 0) == 10");

        // 3.10: 360 degrees
        Vec2 r = Mat3::rotation(deg_to_rad(360)).transform_point({ 1, 0 });
        double miss = std::hypot(double(r.x) - 1, double(r.y));
        std::printf("3.10: R(360 deg)(1,0) = (%.7f, %.3e), distance %.2e\n", r.x, r.y, miss);
        CHECK_CLOSE(miss * 1e7, 1.75, 0.005, "about 1.75e-7");
        CHECK(deg_to_rad(360) == 2 * pif && double(deg_to_rad(360)) > 2 * pi, "twice the float pi, above 2 pi");
        CHECK_CLOSE((double(deg_to_rad(360)) - 2 * pi) * 1e7, 1.748, 0.001, "overshoot");
        CHECK_CLOSE(r.y * 1e7, 1.748, 0.001, "sine of the overshoot");

        // 3.13: R * T
        Vec2 rt = (Mat3::rotation(deg_to_rad(90)) * Mat3::translation({ 100, 50 })).transform_point({ 1, 0 });
        std::printf("3.13: R*T maps (1,0) to (%.2f, %.2f)\n", rt.x, rt.y);
        CHECK(near2(rt, { -50, 101 }, 1e-4f), "(-50, 101)");

        // 3.14: multiplication counts
        const long N = 1000, separate = 3 * 6 * N, composed = 2 * 27 + 6 * N;
        std::printf("3.14: N = %ld: %ld vs %ld multiplications\n", N, separate, composed);
        CHECK(separate == 18000 && composed == 6054, "counts");
        CHECK(18 * 4 <= 54 + 6 * 4 && 18 * 5 > 54 + 6 * 5, "composition wins from N = 5");

        // 3.17: uniform-scale inverse [R^T/s, -R^T t/s]
        const float sc = 2;
        const Mat3 M = Mat3::translation({ 5, 0 }) * Mat3::rotation(deg_to_rad(90)) * Mat3::scale({ sc, sc });
        Mat3 inv = ::rigid_inverse(M); // R^T s and -R^T s t: divide everything by s^2
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 3; ++j) inv.m[i][j] /= sc * sc;
        CHECK(max_abs_diff(M * inv, Mat3{}) < 1e-6f, "uniform scale inverse");

        // 3.18: pitch -90 keeps a + b
        const double deg = pi / 180;
        CHECK(mdiff3(euler(30 * deg, -90 * deg, 10 * deg), euler(20 * deg, -90 * deg, 20 * deg)) < 1e-15,
              "pitch -90: yaw + roll");
        CHECK(mdiff3(euler(30 * deg, -90 * deg, 10 * deg), euler(50 * deg, -90 * deg, 30 * deg)) > 0.1,
              "pitch -90: difference is not invariant");

        // 3.22: U(i) = -i sigma_x
        M2 ui = su2({ 0, 1, 0, 0 });
        CHECK(ui[0] == C(0) && ui[1] == C(0, -1) && ui[2] == C(0, -1) && ui[3] == C(0), "U(i)");
        CHECK(mdist(mul(ui, ui), M2{ C(-1), C(0), C(0), C(-1) }) == 0, "U(i)^2 = -I");

        // 3.25: nlerp is fastest at t = 1/2
        const double W = 1.25;
        auto ang2 = [&](double t) { return 2 * std::atan2(t * std::sin(W), 1 - t + t * std::cos(W)); };
        double best_t = 0, best_v = 0;
        for (int i = 1; i < 1000; ++i) {
            double t = i / 1000.0, v = (ang2(t + 1e-6) - ang2(t - 1e-6)) / 2e-6;
            if (v > best_v) best_v = v, best_t = t;
        }
        std::printf("3.25: nlerp angular speed peaks at t = %.3f (%.4f rad per unit t; slerp 2.5)\n", best_t, best_v);
        std::printf("3.25: at the ends %.4f rad per unit t\n", (ang2(1e-6) - ang2(0)) / 1e-6);
        CHECK_CLOSE((ang2(1e-6) - ang2(0)) / 1e-6, 2 * std::sin(W), 1e-5, "2 sin W at t = 0");
        CHECK_CLOSE(best_t, 0.5, 1e-9, "t = 1/2");
        CHECK_CLOSE(best_v / (2 * std::sin(W)), 1.52, 0.005, "instantaneous ratio 1.52");
        CHECK_CLOSE(2 * W, 2.5, 1e-15, "slerp speed 2 Omega");
        CHECK_CLOSE(best_v, 4 * std::tan(W / 2), 1e-4, "peak speed");
    }

    return book_finish(3);
}
