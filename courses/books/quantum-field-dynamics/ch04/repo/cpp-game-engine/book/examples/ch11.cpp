/* ============================================================================
 * ch11.cpp - the worked examples of Chapter 11, "Collision and Physics".
 *
 * Every number the chapter quotes is printed here and checked against an
 * independent value: a closed form, a second method, or a hand computation.
 * The course's own code (AABB, aabb_overlap, aabb_penetration, CircleShape,
 * circle_overlap, circle_vs_aabb, Body, integrate, demo_collision_and_physics)
 * is included from main.cpp. The integrator and SAT/Minkowski/GJK code
 * follows theory_examples.cpp, chapter 11, in double precision.
 *
 * Build (as `make book-check CH=11` does):
 *   g++ -std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread \
 *       -fsanitize=address,undefined -fno-sanitize-recover=undefined \
 *       -Ibook/examples -o ch11 book/examples/ch11.cpp
 * ========================================================================== */
#define main course_main
#include "../../main.cpp"
#undef main

#include <climits>
#include <cstdio>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

#include "book_check.h"

namespace bk {

/* ---------------------------------------------------------------------------
 * A double-precision 2D vector for the analysis code (as in theory_examples).
 * ------------------------------------------------------------------------- */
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

/* ---------------------------------------------------------------------------
 * Section 11.1: explicit Euler on the course's Body, for comparison.
 * ------------------------------------------------------------------------- */
static void integrate_explicit(Body& body, Vec2 gravity, float dt)
{
    body.position += body.velocity * dt;   /* old velocity first ... */
    body.velocity += gravity * dt;         /* ... then the velocity  */
}

/* ---------------------------------------------------------------------------
 * Section 11.2: integrators on the oscillator x'' = -w^2 x.
 * ------------------------------------------------------------------------- */
struct State {
    double x, v;
};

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

class SemiImplicitEuler final : public Integrator {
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
        return { s.x + h / 6 * (k1.x + 2 * k2.x + 2 * k3.x + k4.x),
                 s.v + h / 6 * (k1.v + 2 * k2.v + 2 * k3.v + k4.v) };
    }
};

static double energy(State s, double w2) { return 0.5 * (s.v * s.v + w2 * s.x * s.x); }

struct Mat2 {
    double a, b, c, d;   /* [[a, b], [c, d]] acting on (x, v) */
};

/* The one-step map is linear here, so its matrix columns are the images of
 * the basis vectors (1, 0) and (0, 1). */
static Mat2 matrix_of(const Integrator& in, double h, double w2)
{
    const State c0 = in.step({ 1, 0 }, h, w2), c1 = in.step({ 0, 1 }, h, w2);
    return { c0.x, c1.x, c0.v, c1.v };
}

static double spectral_radius(const Integrator& in, double h, double w2)
{
    const Mat2 m = matrix_of(in, h, w2);
    const double tr = m.a + m.d, det = m.a * m.d - m.b * m.c, disc = tr * tr - 4 * det;
    if (disc >= 0)
        return std::max(std::fabs((tr + std::sqrt(disc)) / 2), std::fabs((tr - std::sqrt(disc)) / 2));
    return std::sqrt(det); /* complex pair: |lambda|^2 = det */
}

static double determinant(const Integrator& in, double h, double w2)
{
    const Mat2 m = matrix_of(in, h, w2);
    return m.a * m.d - m.b * m.c;
}

/* ---------------------------------------------------------------------------
 * Section 11.3: SAT, the Minkowski difference and GJK (double precision).
 * ------------------------------------------------------------------------- */
class ConvexShape {
public:
    virtual ~ConvexShape() = default;
    virtual V2 support(V2 d) const = 0; /* farthest point in direction d */
};

class Polygon final : public ConvexShape {
public:
    explicit Polygon(std::vector<V2> pts) : pts_(std::move(pts)) {} /* CCW, convex */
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

/* Exercise 11.21: a capsule is a segment swept by a disc. */
class Capsule final : public ConvexShape {
public:
    Capsule(V2 a, V2 b, double r) : a_(a), b_(b), r_(r) {}
    V2 support(V2 d) const override { return (dot(a_, d) > dot(b_, d) ? a_ : b_) + d * (r_ / len(d)); }
    V2 a() const { return a_; }
    V2 b() const { return b_; }
    double radius() const { return r_; }

private:
    V2 a_, b_;
    double r_;
};

/* SAT for convex polygons: every edge normal of both. Returns the signed
 * minimum overlap (negative = separated) and its axis. */
static std::pair<double, V2> sat(const Polygon& a, const Polygon& b, bool normalize = true)
{
    double best = 1e300;
    V2 axis{};
    for (const Polygon* p : { &a, &b }) {
        const auto& q = p->points();
        for (std::size_t i = 0; i < q.size(); ++i) {
            V2 e = q[(i + 1) % q.size()] - q[i];
            V2 n = V2{ e.y, -e.x } * (normalize ? 1.0 / len(e) : 1.0);
            double amin = 1e300, amax = -1e300, bmin = 1e300, bmax = -1e300;
            for (V2 v : a.points()) { amin = std::min(amin, dot(v, n)); amax = std::max(amax, dot(v, n)); }
            for (V2 v : b.points()) { bmin = std::min(bmin, dot(v, n)); bmax = std::max(bmax, dot(v, n)); }
            const double o = std::min(amax - bmin, bmax - amin);
            if (o < best) { best = o; axis = n; }
        }
    }
    return { best, axis };
}

/* Convex hull (Andrew's monotone chain), counter-clockwise. */
static std::vector<V2> hull(std::vector<V2> p)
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

static std::vector<V2> minkowski_difference(const Polygon& a, const Polygon& b)
{
    std::vector<V2> diffs;
    for (V2 p : a.points())
        for (V2 q : b.points()) diffs.push_back(p - q);
    return hull(diffs);
}

/* > 0 inside: the origin's distance to the hull's boundary. */
static double origin_depth_in(const std::vector<V2>& h)
{
    double depth = 1e300;
    for (std::size_t i = 0; i < h.size(); ++i) {
        V2 e = h[(i + 1) % h.size()] - h[i];
        depth = std::min(depth, cross(e, V2{} - h[i]) / len(e));
    }
    return depth;
}

/* GJK: does A - B contain the origin? Needs only support functions. */
static bool gjk(const ConvexShape& A, const ConvexShape& B, int* iterations)
{
    auto sup = [&](V2 d) { return A.support(d) - B.support(-d); };
    std::vector<V2> s{ sup({ 1, 0.3 }) };
    V2 d = -s[0];
    for (int it = 1; it <= 64; ++it) {
        *iterations = it;
        if (dot(d, d) < 1e-24) return true;
        V2 a = sup(d);
        if (dot(a, d) < 0) return false; /* the support point did not pass the origin */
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
            else return true; /* origin inside the triangle */
        }
    }
    return true;
}

/* The same generator as theory_examples.cpp (libstdc++'s mapping of
 * uniform_real_distribution), so the counts match THEORY.md. */
static Polygon random_polygon(std::mt19937& rng)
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

static double point_segment_distance(V2 p, V2 a, V2 b)
{
    const V2 ab = b - a;
    const double t = std::clamp(dot(p - a, ab) / dot(ab, ab), 0.0, 1.0);
    return len(p - (a + ab * t));
}

static bool inside_polygon(V2 p, const Polygon& poly)
{
    const auto& q = poly.points();
    for (std::size_t i = 0; i < q.size(); ++i)
        if (cross(q[(i + 1) % q.size()] - q[i], p - q[i]) < 0) return false;
    return true;
}

/* Signed distance from a disc's centre to a polygon (negative inside). */
static double disc_polygon_distance(const Disc& d, const Polygon& p)
{
    const auto& q = p.points();
    double best = 1e300;
    for (std::size_t i = 0; i < q.size(); ++i) best = std::min(best, point_segment_distance(d.center(), q[i], q[(i + 1) % q.size()]));
    return inside_polygon(d.center(), p) ? -best : best;
}

static bool segments_cross(V2 a, V2 b, V2 c, V2 d)
{
    const double d1 = cross(b - a, c - a), d2 = cross(b - a, d - a);
    const double d3 = cross(d - c, a - c), d4 = cross(d - c, b - c);
    return ((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0));
}

/* Distance from segment ab to a convex polygon (0 if they intersect). */
static double segment_polygon_distance(V2 a, V2 b, const Polygon& p)
{
    if (inside_polygon(a, p) || inside_polygon(b, p)) return 0;
    const auto& q = p.points();
    double best = 1e300;
    for (std::size_t i = 0; i < q.size(); ++i) {
        V2 c = q[i], d = q[(i + 1) % q.size()];
        if (segments_cross(a, b, c, d)) return 0;
        best = std::min({ best, point_segment_distance(a, c, d), point_segment_distance(b, c, d),
                          point_segment_distance(c, a, b) });
    }
    return best;
}

struct RandomPairStats {
    int pairs = 0, hits = 0, sat_mink = 0, sat_gjk = 0, depth_match = 0, max_it = 0;
    int hull_n_plus_m = 0;
    long total_it = 0;
    int disc_pairs = 0, disc_agree = 0, disc_max_it = 0;
};

static RandomPairStats random_pair_experiment()
{
    RandomPairStats st;
    std::mt19937 rng(2024);
    const int trials = 3000;
    for (int t = 0; t < trials; ++t) {
        Polygon a = random_polygon(rng), b = random_polygon(rng);
        auto [overlap, axis] = sat(a, b);
        (void)axis;
        if (std::fabs(overlap) < 1e-6) continue; /* touching: skip the measure-zero tie */
        const std::vector<V2> h = minkowski_difference(a, b);
        const double depth = origin_depth_in(h);
        int it = 0;
        const bool g = gjk(a, b, &it);
        st.max_it = std::max(st.max_it, it);
        st.total_it += it;
        ++st.pairs;
        st.hits += overlap > 0;
        st.sat_mink += (overlap > 0) == (depth > 0);
        st.sat_gjk += (overlap > 0) == g;
        if (overlap > 0 && std::fabs(depth - overlap) < 1e-9) ++st.depth_match;
        st.hull_n_plus_m += h.size() == a.points().size() + b.points().size();
    }
    for (int t = 0; t < trials; ++t) {
        Polygon p = random_polygon(rng);
        std::uniform_real_distribution<double> u(-2.5, 2.5);
        Disc d({ u(rng), u(rng) }, 0.3 + std::fabs(u(rng)) * 0.3);
        const double dist = disc_polygon_distance(d, p);
        if (std::fabs(dist - d.radius()) < 1e-6) continue;
        int it = 0;
        ++st.disc_pairs;
        st.disc_agree += gjk(d, p, &it) == (dist < d.radius());
        st.disc_max_it = std::max(st.disc_max_it, it);
    }
    return st;
}

/* ---------------------------------------------------------------------------
 * Section 11.4: swept AABB (time of impact) by the slab method on the
 * Minkowski-expanded target.
 * ------------------------------------------------------------------------- */
struct Hit {
    float t;      /* fraction of the frame, in [0, 1] */
    Vec2 normal;  /* face of b that was hit */
};

static std::optional<Hit> sweep_aabb(const AABB& a, Vec2 move, const AABB& b)
{
    /* Moving a by t*move hits b iff the point a.min, moving by t*move,
     * enters b expanded by a's size: [b.min - size, b.max]. */
    const Vec2 size = a.max - a.min;
    const float lo[2] = { b.min.x - size.x, b.min.y - size.y };
    const float hi[2] = { b.max.x, b.max.y };
    const float p[2] = { a.min.x, a.min.y };
    const float v[2] = { move.x, move.y };
    float t_enter = -std::numeric_limits<float>::infinity();
    float t_exit = std::numeric_limits<float>::infinity();
    int axis = -1;
    for (int k = 0; k < 2; ++k) {
        if (v[k] == 0.0f) {
            if (p[k] <= lo[k] || p[k] >= hi[k]) return std::nullopt; /* never inside this slab */
            continue;
        }
        float t0 = (lo[k] - p[k]) / v[k], t1 = (hi[k] - p[k]) / v[k];
        if (t0 > t1) std::swap(t0, t1);
        if (t0 > t_enter) { t_enter = t0; axis = k; }
        t_exit = std::min(t_exit, t1);
    }
    if (axis < 0 || t_enter > t_exit || t_enter < 0.0f || t_enter > 1.0f) return std::nullopt;
    Vec2 n{};
    if (axis == 0) n.x = v[0] > 0 ? -1.0f : 1.0f;
    else n.y = v[1] > 0 ? -1.0f : 1.0f;
    return Hit{ t_enter, n };
}

/* The course's bounce, factored out so it can run for many steps. */
static void ball_step(Body& ball, float dt, float restitution, int* bounces)
{
    integrate(ball, Vec2{ 0.0f, -units::GRAVITY }, dt);
    if (ball.position.y < 0.0f) {
        ball.position.y = 0.0f;
        ball.velocity.y = -ball.velocity.y * restitution;
        ++*bounces;
    }
}

} // namespace bk

using namespace bk;

int main()
{
    const double kPi = std::acos(-1.0);

    /* ===================================================================
     * 11.1 Shapes and overlap tests
     * ================================================================= */
    example("11.1", "Boxes as two corners");
    {
        AABB player{ { 0, 0 }, { 2, 2 } };
        AABB wall{ { 1.5f, 0 }, { 4, 4 } };
        AABB touching{ .min = { .x = 2, .y = 0 }, .max = { .x = 4, .y = 4 } }; /* C++20 designated */
        std::printf("sizeof: Vec2 %zu, AABB %zu, CircleShape %zu, Body %zu\n", sizeof(Vec2), sizeof(AABB),
                    sizeof(CircleShape), sizeof(Body));
        std::printf("aggregate: %s, trivially copyable: %s\n", std::is_aggregate_v<AABB> ? "yes" : "no",
                    std::is_trivially_copyable_v<AABB> ? "yes" : "no");
        std::printf("player [0,2]x[0,2] vs wall [1.5,4]x[0,4]: %s\n", aabb_overlap(player, wall) ? "overlap" : "apart");
        std::printf("player vs box sharing the edge x = 2:  %s\n", aabb_overlap(player, touching) ? "overlap" : "apart");
        CHECK(sizeof(Vec2) == 2 * sizeof(float) && sizeof(AABB) == 4 * sizeof(float), "AABB is four floats");
        CHECK(sizeof(CircleShape) == 12 && sizeof(Body) == 16, "CircleShape 12, Body 16");
        CHECK(std::is_aggregate_v<AABB> && std::is_trivially_copyable_v<AABB>, "AABB is a trivially copyable aggregate");
        CHECK(aabb_overlap(player, wall) && aabb_overlap(wall, player), "player and wall overlap (symmetric)");
        CHECK(!aabb_overlap(player, touching), "touching boxes do not overlap with strict <");
        /* independent check: interval overlap lengths */
        const float ox = std::min(player.max.x, wall.max.x) - std::max(player.min.x, wall.min.x);
        const float oy = std::min(player.max.y, wall.max.y) - std::max(player.min.y, wall.min.y);
        CHECK(ox == 0.5f && oy == 2.0f, "overlap region is 0.5 by 2");
    }

    example("11.2", "The least-penetration push");
    {
        AABB player{ { 0, 0 }, { 2, 2 } };
        const AABB wall{ { 1.5f, 0 }, { 4, 4 } };
        const float right = wall.max.x - player.min.x, left = player.max.x - wall.min.x;
        const float down = wall.max.y - player.min.y, up = player.max.y - wall.min.y;
        const Vec2 push = aabb_penetration(player, wall);
        std::printf("push_right %.2f  push_left %.2f  push_down %.2f  push_up %.2f\n", right, left, down, up);
        std::printf("aabb_penetration -> (%.2f, %.2f)\n", push.x, push.y);
        player.min += push;
        player.max += push;
        std::printf("after the push: player [%.2f,%.2f], overlap %s\n", player.min.x, player.max.x,
                    aabb_overlap(player, wall) ? "yes" : "no");
        CHECK(right == 4.0f && left == 0.5f && down == 4.0f && up == 2.0f, "the four push distances");
        CHECK(push.x == -0.5f && push.y == 0.0f, "push is (-0.5, 0)");
        CHECK(player.max.x == wall.min.x && !aabb_overlap(player, wall), "pushed box touches, no overlap");
    }

    example("11.3", "Sliding versus sticking");
    {
        const AABB floor{ { -10, -5 }, { 10, 0 } };
        const Vec2 step{ 0.5f, -0.5f };
        AABB slide{ { 0, 0.2f }, { 1, 1.2f } };
        AABB stick = slide;
        int slide_pushes = 0;
        for (int frame = 0; frame < 6; ++frame) {
            slide.min += step;
            slide.max += step;
            if (aabb_overlap(slide, floor)) {
                const Vec2 p = aabb_penetration(slide, floor);
                slide.min += p;
                slide.max += p;
                ++slide_pushes;
            }
            AABB moved{ stick.min + step, stick.max + step };
            if (!aabb_overlap(moved, floor)) stick = moved; /* "undo the move" policy */
        }
        std::printf("6 frames of (+0.5, -0.5) into a floor at y = 0\n");
        std::printf("least-penetration push: x = %.2f, y = %.2f (%d pushes)\n", slide.min.x, slide.min.y, slide_pushes);
        std::printf("undo-the-move:          x = %.2f, y = %.2f\n", stick.min.x, stick.min.y);
        CHECK(slide.min.x == 3.0f && std::fabs(slide.min.y) < 1e-6f, "sliding box advanced 6 x 0.5 = 3");
        CHECK(slide_pushes == 6, "pushed every frame");
        CHECK(stick.min.x == 0.0f && stick.min.y == 0.2f, "undo policy never moved");
    }

    example("11.4", "Circles by squared distance");
    {
        const CircleShape bomb{ { 0, 0 }, 3.0f }, crate{ { 4, 0 }, 1.5f };
        const CircleShape kiss{ { 4.5f, 0 }, 1.5f };
        const Vec2 d = crate.center - bomb.center;
        const float r = bomb.radius + crate.radius;
        std::printf("bomb r=3 at (0,0), crate r=1.5 at (4,0): |d|^2 = %.2f, (r1+r2)^2 = %.2f -> %s\n", dot(d, d), r * r,
                    circle_overlap(bomb, crate) ? "hit" : "miss");
        std::printf("crate moved to (4.5,0), exactly touching: %s\n", circle_overlap(bomb, kiss) ? "hit" : "miss");
        CHECK(dot(d, d) == 16.0f && r * r == 20.25f, "16 < 20.25");
        CHECK(circle_overlap(bomb, crate) && !circle_overlap(bomb, kiss), "hit, then touching is a miss");
        CHECK(std::sqrt(dot(d, d)) < r, "sqrt version agrees");
    }

    example("11.5", "Circle against box by clamping");
    {
        const CircleShape bomb{ { 0, 0 }, 3.0f };
        const AABB wall{ { 1.5f, 0 }, { 4, 4 } };
        const CircleShape near_corner{ { 5, 5 }, 1.2f };
        const Vec2 c1{ clampf(0, 1.5f, 4), clampf(0, 0, 4) };
        const Vec2 c2{ clampf(5, 1.5f, 4), clampf(5, 0, 4) };
        const Vec2 d2 = near_corner.center - c2;
        const AABB corner_box{ { 5 - 1.2f, 5 - 1.2f }, { 5 + 1.2f, 5 + 1.2f } };
        std::printf("bomb: closest point (%.1f, %.1f), distance^2 %.2f < 9 -> %s\n", c1.x, c1.y, dot(c1, c1),
                    circle_vs_aabb(bomb, wall) ? "hit" : "miss");
        std::printf("circle r=1.2 at (5,5): closest (%.1f, %.1f), distance %.3f -> %s\n", c2.x, c2.y,
                    std::sqrt(dot(d2, d2)), circle_vs_aabb(near_corner, wall) ? "hit" : "miss");
        std::printf("  but its bounding box overlaps the wall: %s\n", aabb_overlap(corner_box, wall) ? "yes" : "no");
        CHECK(c1.x == 1.5f && c1.y == 0.0f && circle_vs_aabb(bomb, wall), "bomb hits wall at (1.5, 0)");
        CHECK_CLOSE(std::sqrt(dot(d2, d2)), std::sqrt(2.0), 1e-6, "corner distance is sqrt 2");
        CHECK(!circle_vs_aabb(near_corner, wall) && aabb_overlap(corner_box, wall), "box test false positive");
    }

    /* ===================================================================
     * 11.2 Integrating motion
     * ================================================================= */
    example("11.6", "One step, two orders");
    {
        const Vec2 g{ 0.0f, -units::GRAVITY };
        const float h = 0.1f;
        Body semi{ { 0, 10 }, { 0, 0 } }, expl = semi;
        integrate(semi, g, h);
        integrate_explicit(expl, g, h);
        const double exact = 10.0 - 0.5 * 9.81 * 0.01;
        std::printf("after one step of 0.1 s from rest at y = 10:\n");
        std::printf("  semi-implicit (course): y = %.5f, vy = %.3f\n", semi.position.y, semi.velocity.y);
        std::printf("  explicit Euler:         y = %.5f, vy = %.3f\n", expl.position.y, expl.velocity.y);
        std::printf("  exact:                  y = %.5f, vy = %.3f\n", exact, -0.981);
        CHECK_CLOSE(semi.position.y, 10.0 - 9.81 * 0.01, 1e-6, "semi-implicit y = y0 - g h^2");
        CHECK(expl.position.y == 10.0f, "explicit Euler has not moved");
        CHECK_CLOSE(exact - semi.position.y, 9.81 * 0.01 / 2, 1e-6, "semi-implicit ahead by g h^2 / 2");
        CHECK_CLOSE(expl.position.y - exact, 9.81 * 0.01 / 2, 1e-6, "explicit behind by g h^2 / 2");
        CHECK(semi.velocity.y == expl.velocity.y, "same velocity");
    }

    example("11.7", "The course's collision demo");
    {
        demo_collision_and_physics(); /* prints its own lines */
        /* Independent reconstruction of the fall in double precision. */
        const double g = 9.81, h = 0.1, y0 = 10.0;
        int bounce_step = 0;
        for (int n = 1; n <= 16 && !bounce_step; ++n)
            if (y0 - g * h * h * n * (n + 1) / 2 < 0) bounce_step = n;
        const double t_exact = std::sqrt(2 * y0 / g);
        const double y13 = y0 - g * h * h * 13 * 14 / 2;
        const double lead = (y0 - 0.5 * g * 1.4 * 1.4) - (y0 - g * h * h * 14 * 15 / 2);
        const double v_after = 0.6 * g * 1.4;
        std::printf("closed form: y13 = %.2f, first y < 0 at step %d (t = %.1f s), exact landing %.2f s\n", y13,
                    bounce_step, bounce_step * h, t_exact);
        std::printf("lead over the exact fall at t = 1.4 s: %.2f m = g h t / 2; rebound 0.6 * %.3f = %.2f\n", lead,
                    g * 1.4, v_after);
        CHECK(bounce_step == 14, "bounce in step 14");
        CHECK_CLOSE(t_exact, 1.4278, 1e-4, "exact landing time");
        CHECK_CLOSE(lead, g * h * 1.4 / 2, 1e-9, "lead g h t / 2");
        CHECK_CLOSE(y13, 1.0729, 1e-4, "y after 13 steps");
        /* Re-run the course's loop to check its float values. */
        Body ball{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
        int bounces = 0;
        float y_at[17] = {}, v_at[17] = {};
        for (int s = 1; s <= 16; ++s) {
            ball_step(ball, 0.1f, 0.6f, &bounces);
            y_at[s] = ball.position.y;
            v_at[s] = ball.velocity.y;
        }
        CHECK(bounces == 1 && y_at[14] == 0.0f && v_at[13] < 0 && v_at[14] > 0, "one bounce, in step 14");
        CHECK_CLOSE(v_at[14], v_after, 1e-5, "rebound speed 8.24");
        CHECK_CLOSE(y_at[12], 2.3482, 1e-4, "y after 12 steps (old demo's last value)");
    }

    /* ---- the oscillator ---- */
    const ExplicitEuler ee;
    const SemiImplicitEuler se;
    const VelocityVerlet vv;
    const RK4 rk;
    const Integrator* all[] = { &ee, &se, &vv, &rk };

    example("11.8", "Each method is a matrix");
    {
        const double h = 0.1;
        for (const Integrator* in : all) {
            const Mat2 m = matrix_of(*in, h, 1.0);
            std::printf("%-20s [[%.6f, %.6f], [%.6f, %.6f]]  det %.6f  rho %.10f\n", in->name(), m.a, m.b, m.c, m.d,
                        determinant(*in, h, 1.0), spectral_radius(*in, h, 1.0));
        }
        CHECK_CLOSE(spectral_radius(ee, h, 1), std::sqrt(1.01), 1e-14, "explicit rho = sqrt(1 + h^2)");
        CHECK_CLOSE(determinant(ee, h, 1), 1.01, 1e-14, "explicit det = 1 + h^2");
        CHECK_CLOSE(determinant(se, h, 1), 1.0, 1e-14, "semi-implicit det = 1");
        CHECK_CLOSE(determinant(vv, h, 1), 1.0, 1e-14, "Verlet det = 1");
        CHECK_CLOSE(spectral_radius(se, h, 1), 1.0, 1e-14, "semi-implicit rho = 1");
        CHECK_CLOSE(spectral_radius(rk, h, 1), std::sqrt(1 - 1e-6 / 72 + 1e-8 / 576), 1e-14, "RK4 |R(ih)|");
        CHECK_CLOSE(1 - spectral_radius(rk, h, 1), 1e-6 / 144, 2e-3 * 1e-6 / 144, "RK4 rho = 1 - h^6/144");
        const Mat2 m = matrix_of(se, h, 1.0);
        CHECK_CLOSE(m.a, 1 - h * h, 1e-15, "semi-implicit A11 = 1 - h^2 w^2");
        CHECK_CLOSE(m.a + m.d, 2 - h * h, 1e-15, "trace 2 - h^2 w^2");
    }

    example("11.9", "The stability edge");
    {
        const double r19 = spectral_radius(se, 1.9, 1), r21 = spectral_radius(se, 2.1, 1);
        const double re = spectral_radius(ee, 0.01, 1);
        std::printf("semi-implicit Euler: rho(hw = 1.9) = %.6f, rho(hw = 2.1) = %.6f\n", r19, r21);
        std::printf("explicit Euler:      rho(hw = 0.01) = %.6f\n", re);
        double max19 = 0, max21 = 0;
        State a{ 1, 0 }, b{ 1, 0 };
        for (int i = 0; i < 20; ++i) {
            a = se.step(a, 1.9, 1);
            b = se.step(b, 2.1, 1);
            max19 = std::max(max19, std::fabs(a.x));
            max21 = std::max(max21, std::fabs(b.x));
        }
        const double bound19 = 1 / std::sqrt(1 - 1.9 * 1.9 / 4);
        std::printf("20 steps from x = 1: max|x| = %.4f at hw = 1.9 (bound %.4f), %.3e at hw = 2.1\n", max19, bound19,
                    max21);
        const double dt = 1.0 / 60.0;
        std::printf("at 60 Hz: stiffest stable w = 2/h = %.0f rad/s (%.1f Hz); Nyquist pi/h = %.1f rad/s (%.0f Hz)\n",
                    2 / dt, 2 / dt / (2 * kPi), kPi / dt, kPi / dt / (2 * kPi));
        const double tr21 = 2 - 2.1 * 2.1;
        CHECK_CLOSE(r19, 1.0, 1e-12, "rho(1.9) = 1");
        CHECK_CLOSE(r21, (-tr21 + std::sqrt(tr21 * tr21 - 4)) / 2, 1e-12, "rho(2.1) closed form");
        CHECK_CLOSE(re, std::sqrt(1.0001), 1e-12, "explicit rho(0.01)");
        CHECK(max19 <= bound19 + 1e-12 && max19 > 0.9 * bound19, "hw = 1.9 bounded by its ellipse");
        CHECK(max21 > 1e5, "hw = 2.1 explodes");
        CHECK_CLOSE(2 / dt, 120, 1e-12, "120 rad/s");
        CHECK_CLOSE(2 / dt / (2 * kPi), 19.0986, 1e-4, "19.1 Hz");
    }

    /* Long runs for 11.11-11.13. */
    const double h = 0.1, e0 = 0.5;
    double err1k[4] = {}, err100k[4] = {}, max1k[4] = {}, min_all[4] = {}, max_all[4] = {};
    for (int k = 0; k < 4; ++k) {
        State s{ 1, 0 };
        min_all[k] = 1e300;
        max_all[k] = -1e300;
        const int nsteps = (k == 0) ? 1000 : 100000;
        for (int i = 1; i <= nsteps; ++i) {
            s = all[k]->step(s, h, 1.0);
            const double rel = energy(s, 1.0) / e0 - 1;
            if (i == 1000) err1k[k] = std::fabs(rel);
            if (i <= 1000) max1k[k] = std::max(max1k[k], std::fabs(rel));
            min_all[k] = std::min(min_all[k], rel);
            max_all[k] = std::max(max_all[k], rel);
        }
        err100k[k] = std::fabs(energy(s, 1.0) / e0 - 1);
    }

    example("11.10", "Energy over a long run");
    {
        std::printf("oscillator w = 1, h = 0.1, from (x, v) = (1, 0): |E/E0 - 1|\n");
        std::printf("%-20s %10s %10s %12s\n", "method", "n = 1e3", "n = 1e5", "max n <= 1e3");
        for (int k = 0; k < 4; ++k) {
            char e5[16];
            if (k == 0) std::snprintf(e5, sizeof e5, "--");
            else std::snprintf(e5, sizeof e5, "%.2e", err100k[k]);
            std::printf("%-20s %10.2e %10s %12.2e\n", all[k]->name(), err1k[0 + k], e5, max1k[k]);
        }
        CHECK_CLOSE(err1k[0], std::pow(1.01, 1000) - 1, 1e-9, "explicit: (1 + h^2)^1000 - 1");
        CHECK_CLOSE(err1k[0], 2.0959e4, 1e-4, "about 2.10e4");
        CHECK(max1k[1] < 0.06 && err100k[1] < 0.06, "semi-implicit bounded");
        CHECK_CLOSE(err1k[1], 4.26e-2, 0.01, "semi-implicit 1e3: 4.26e-2");
        CHECK_CLOSE(err100k[1], 1.75e-2, 0.01, "semi-implicit 1e5: 1.75e-2");
        CHECK(max1k[2] <= 0.0025 + 1e-12 && err100k[2] < 0.0025, "Verlet inside h^2/4");
        CHECK_CLOSE(err1k[2], 5.52e-4, 0.01, "Verlet 1e3");
        CHECK_CLOSE(err100k[2], 2.37e-3, 0.01, "Verlet 1e5");
        CHECK_CLOSE(err1k[3], 1000 * 1e-6 / 72, 0.01, "RK4 1e3 = 1e3 h^6/72");
        CHECK_CLOSE(err100k[3], 1 - std::pow(1 - 1e-6 / 72 + 1e-8 / 576, 1e5), 1e-6, "RK4 1e5 geometric");
    }

    example("11.11", "The shadow Hamiltonian");
    {
        State s{ 1, 0 };
        auto shadow = [&](State q) { return q.v * q.v + q.x * q.x - h * q.x * q.v; };
        const double h0 = shadow(s);
        double drift = 0;
        for (int i = 0; i < 100000; ++i) {
            s = se.step(s, h, 1.0);
            drift = std::max(drift, std::fabs(shadow(s) - h0));
        }
        std::printf("H~ = v^2 + w^2 x^2 - h w^2 x v: max drift over 1e5 steps %.2e\n", drift);
        std::printf("E/E0 - 1 over 1e5 steps: max %+.4e (h/(2-h) = %.4e), min %+.4e (-h/(2+h) = %+.4e)\n",
                    max_all[1], h / (2 - h), min_all[1], -h / (2 + h));
        CHECK(drift < 1e-13, "shadow Hamiltonian conserved to rounding");
        CHECK_CLOSE(drift, 2.05e-14, 0.05, "drift 2.05e-14 on this platform");
        CHECK(max_all[1] <= h / (2 - h) + 1e-12 && max_all[1] > 0.999 * h / (2 - h), "upper edge of band");
        CHECK(min_all[1] >= -h / (2 + h) - 1e-12 && min_all[1] < -0.999 * h / (2 + h), "lower edge of band");
        CHECK_CLOSE(max1k[1], 0.0526, 0.002, "max over 1e3 steps 5.26e-2");
    }

    example("11.12", "Order is not everything");
    {
        const double verlet_band = h * h / 4;
        std::printf("Verlet: min E/E0 - 1 = %.4e (-h^2/4 = %.4e), max %s 0\n", min_all[2], -verlet_band, max_all[2] <= 1e-12 ? "<=" : ">");
        std::printf("RK4:    |E/E0 - 1| = %.3e at 1e3 (1e3 h^6/72 = %.3e), %.3e at 1e5 (1e5 h^6/72 = %.3e)\n",
                    err1k[3], 1e3 * 1e-6 / 72, err100k[3], 1e5 * 1e-6 / 72);
        State s{ 1, 0 };
        long cross_n = 0;
        for (long i = 1; i <= 400000; ++i) {
            s = rk.step(s, h, 1.0);
            if (1 - energy(s, 1.0) / e0 > verlet_band) { cross_n = i; break; }
        }
        std::printf("RK4's loss first exceeds Verlet's worst error h^2/4 at n = %ld (18/h^4 = %.0f)\n", cross_n,
                    18 / std::pow(h, 4));
        CHECK(min_all[2] >= -verlet_band - 1e-12 && max_all[2] <= 1e-12, "Verlet band [-h^2/4, 0]");
        CHECK(min_all[2] < -0.9999 * verlet_band, "Verlet reaches the band edge");
        CHECK(err100k[3] < err100k[2], "at 1e5 RK4 is still better than Verlet");
        CHECK(std::labs(cross_n - 180000) < 0.01 * 180000, "crossover near 1.8e5");
    }

    /* ===================================================================
     * 11.3 SAT, Minkowski difference, GJK
     * ================================================================= */
    example("11.13", "A separating axis between two triangles");
    {
        const Polygon a({ { 0, 0 }, { 2, 0 }, { 0, 2 } });
        const Polygon b({ { 1.2, 1.2 }, { 3, 1 }, { 1, 3 } });
        auto [overlap, axis] = sat(a, b);
        std::printf("bounding boxes [0,2]^2 and [1,3]^2 overlap; SAT overlap %.4f on axis (%.4f, %.4f)\n", overlap,
                    axis.x, axis.y);
        int it = 0;
        const bool g = gjk(a, b, &it);
        std::printf("separated: %s; GJK agrees: %s\n", overlap < 0 ? "yes" : "no", g ? "no" : "yes");
        CHECK_CLOSE(overlap, (2 - 2.4) / std::sqrt(2.0), 1e-12, "gap (2 - 2.4)/sqrt 2");
        CHECK_CLOSE(axis.x, 1 / std::sqrt(2.0), 1e-12, "axis is the hypotenuse normal");
        CHECK(!g, "GJK says disjoint");
    }

    example("11.14", "SAT reproduces aabb_penetration");
    {
        const Polygon player({ { 0, 0 }, { 2, 0 }, { 2, 2 }, { 0, 2 } });
        const Polygon wall({ { 1.5, 0 }, { 4, 0 }, { 4, 4 }, { 1.5, 4 } });
        auto [overlap, axis] = sat(player, wall);
        const Vec2 course = aabb_penetration(AABB{ { 0, 0 }, { 2, 2 } }, AABB{ { 1.5f, 0 }, { 4, 4 } });
        std::printf("SAT: overlap %.2f along (%.0f, %.0f); aabb_penetration: (%.2f, %.2f)\n", overlap, axis.x + 0.0, axis.y + 0.0,
                    course.x, course.y);
        CHECK_CLOSE(overlap, 0.5, 1e-12, "MTV length 0.5");
        CHECK(std::fabs(axis.x) == 1 && axis.y == 0, "x axis");
        CHECK_CLOSE(std::fabs(course.x), overlap, 1e-7, "same length as the course");
    }

    example("11.15", "The Minkowski difference of two boxes");
    {
        const Polygon player({ { 0, 0 }, { 2, 0 }, { 2, 2 }, { 0, 2 } });
        const Polygon wall({ { 1.5, 0 }, { 4, 0 }, { 4, 4 }, { 1.5, 4 } });
        const std::vector<V2> h4 = minkowski_difference(player, wall);
        std::printf("16 differences -> hull of %zu vertices:", h4.size());
        for (V2 p : h4) std::printf(" (%.1f, %.1f)", p.x, p.y);
        std::printf("\norigin depth inside A - B: %.2f\n", origin_depth_in(h4));
        CHECK(h4.size() == 4, "a box");
        CHECK_CLOSE(origin_depth_in(h4), 0.5, 1e-12, "depth = MTV = 0.5");
        const Polygon far({ { 5, 0 }, { 6, 0 }, { 6, 1 }, { 5, 1 } });
        CHECK(origin_depth_in(minkowski_difference(player, far)) < 0, "disjoint: origin outside");
    }

    const RandomPairStats st = random_pair_experiment();

    example("11.16", "SAT and Minkowski agree");
    {
        std::printf("%d random convex polygon pairs (%d overlapping): SAT == Minkowski on %d\n", st.pairs, st.hits,
                    st.sat_mink);
        std::printf("SAT depth == origin depth in A - B on %d/%d; hull has n + m vertices in %d/%d\n", st.depth_match,
                    st.hits, st.hull_n_plus_m, st.pairs);
        CHECK(st.pairs == 3000 && st.hits == 1072, "3000 pairs, 1072 overlapping (as THEORY.md)");
        CHECK(st.sat_mink == st.pairs && st.depth_match == st.hits, "complete agreement");
    }

    example("11.17", "Support functions");
    {
        const Polygon sq({ { 0, 0 }, { 2, 0 }, { 2, 2 }, { 0, 2 } });
        const Disc disc({ 0, 0 }, 3);
        const V2 p = sq.support({ 1, 0.3 }), q = disc.support({ 1, 1 });
        std::printf("square support(1, 0.3) = (%.0f, %.0f); disc r=3 support(1, 1) = (%.4f, %.4f)\n", p.x, p.y, q.x, q.y);
        std::printf("sizeof: Polygon %zu (vptr + vector), Disc %zu (vptr + V2 + double)\n", sizeof(Polygon), sizeof(Disc));
        /* s_{A-B}(d) = s_A(d) - s_B(-d) against brute force over all differences */
        std::mt19937 rng(7);
        int agree = 0;
        const Polygon tri({ { 1.2, 1.2 }, { 3, 1 }, { 1, 3 } });
        for (int i = 0; i < 1000; ++i) {
            const double ang = (rng() / 4294967296.0) * 2 * kPi;
            const V2 d{ std::cos(ang), std::sin(ang) };
            const double best = dot(sq.support(d) - tri.support(-d), d);
            double brute = -1e300;
            for (V2 a : sq.points())
                for (V2 b : tri.points()) brute = std::max(brute, dot(a - b, d));
            agree += std::fabs(best - brute) < 1e-12;
        }
        std::printf("s_A(d) - s_B(-d) matches the brute-force maximum over 12 differences in %d/1000 directions\n", agree);
        CHECK(p.x == 2 && p.y == 2, "square support");
        CHECK_CLOSE(q.x, 3 / std::sqrt(2.0), 1e-12, "disc support");
        CHECK(sizeof(Polygon) == sizeof(void*) + sizeof(std::vector<V2>), "Polygon = vptr + vector");
        CHECK(sizeof(Disc) == sizeof(void*) + sizeof(V2) + sizeof(double), "Disc = vptr + V2 + double");
        CHECK(agree == 1000, "Minkowski support identity");
    }

    example("11.18", "GJK on random pairs");
    {
        std::printf("%d polygon pairs: SAT == GJK on %d, GJK iterations <= %d (mean %.2f)\n", st.pairs, st.sat_gjk,
                    st.max_it, static_cast<double>(st.total_it) / st.pairs);
        std::printf("disc vs polygon: GJK agrees with the exact distance on %d/%d, iterations <= %d\n", st.disc_agree,
                    st.disc_pairs, st.disc_max_it);
        CHECK(st.sat_gjk == st.pairs, "SAT == GJK");
        CHECK(st.max_it <= 5, "at most 5 iterations");
        CHECK(st.disc_agree == st.disc_pairs && st.disc_pairs == 3000, "discs 3000/3000");
    }

    /* ===================================================================
     * 11.4 When sampling fails
     * ================================================================= */
    example("11.19", "A bullet through a wall");
    {
        const AABB wall{ { 50, -10 }, { 52, 10 } };
        const float speed = 600.0f, h60 = 1.0f / 60.0f;
        auto run = [&](int substeps) {
            AABB bullet{ { 3, 0 }, { 4, 1 } };
            const float dx = speed * h60 / static_cast<float>(substeps);
            for (int s = 0; s < 6 * substeps; ++s) {
                bullet.min.x += dx;
                bullet.max.x += dx;
                if (aabb_overlap(bullet, wall)) return s + 1;
            }
            return 0;
        };
        const int hit1 = run(1), hit4 = run(4);
        std::printf("600 units/s at 60 Hz = %.0f units per step; bullet 1 wide, wall 2 thick\n", speed * h60);
        std::printf("1 substep:  %s\n", hit1 ? "hit" : "no hit in 6 frames (tunnelled from x = 43 to x = 53)");
        std::printf("4 substeps: hit at substep %d (displacement %.1f < 3)\n", hit4, speed * h60 / 4);
        CHECK(hit1 == 0, "tunnels");
        CHECK(hit4 == 19, "4 substeps catch it at substep 19");
        CHECK_CLOSE(speed * h60, 10.0, 1e-6, "10 units per step");
    }

    example("11.20", "Time of impact by the slab method");
    {
        const AABB bullet{ { 43, 0 }, { 44, 1 } };
        const AABB wall{ { 50, -10 }, { 52, 10 } };
        const auto hit = sweep_aabb(bullet, { 10, 0 }, wall);
        std::printf("bullet [43,44] moving +10 against wall [50,52]: t = %.3f, contact at x = %.1f, normal (%.0f, %.0f)\n",
                    hit ? hit->t : -1.0f, hit ? 44 + 10 * hit->t : -1.0f, hit ? hit->normal.x : 0.0f,
                    hit ? hit->normal.y : 0.0f);
        const AABB a{ { 0, 0 }, { 1, 1 } }, b{ { 5, 2 }, { 9, 9 } };
        const auto h2 = sweep_aabb(a, { 8, 4 }, b);
        const auto miss = sweep_aabb(a, { 8, -4 }, b);
        std::printf("unit box moving (8, 4) toward [5,9]x[2,9]: t = %.3f, normal (%.0f, %.0f); moving (8, -4): %s\n",
                    h2 ? h2->t : -1.0f, h2 ? h2->normal.x : 0.0f, h2 ? h2->normal.y : 0.0f, miss ? "hit" : "miss");
        CHECK(hit && hit->t == 0.6f && hit->normal.x == -1.0f, "t = 0.6 on the -x face");
        CHECK(h2 && h2->t == 0.5f && h2->normal.x == -1.0f, "t = 0.5, x face");
        CHECK(!miss, "moving away misses");
    }

    example("11.21", "Resting contact never rests");
    {
        Body ball{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
        int bounces = 0;
        for (int s = 0; s < 300; ++s) bk::ball_step(ball, 0.1f, 0.6f, &bounces);
        const double fixed_point = 0.6 * 9.81 * 0.1 / 1.6;
        int last_steps_bouncing = 0;
        for (int s = 0; s < 10; ++s) {
            int before = bounces;
            bk::ball_step(ball, 0.1f, 0.6f, &bounces);
            last_steps_bouncing += bounces > before;
        }
        std::printf("after 310 steps: y = %.2f, vy = %.4f, floor contacts in the last 10 steps: %d\n",
                    ball.position.y, ball.velocity.y, last_steps_bouncing);
        std::printf("fixed point of v -> 0.6 (g h - v): v* = e g h / (1 + e) = %.4f\n", fixed_point);
        CHECK(last_steps_bouncing == 10, "contact every step");
        CHECK_CLOSE(ball.velocity.y, fixed_point, 1e-5, "velocity sits at the fixed point");
        /* With a rest threshold the ball sleeps. */
        Body b2{ { 0.0f, 10.0f }, { 0.0f, 0.0f } };
        int contacts = 0, sleep_step = -1;
        for (int s = 1; s <= 310 && sleep_step < 0; ++s) {
            integrate(b2, Vec2{ 0.0f, -units::GRAVITY }, 0.1f);
            if (b2.position.y < 0.0f) {
                b2.position.y = 0.0f;
                b2.velocity.y = -b2.velocity.y * 0.6f;
                ++contacts;
                if (b2.velocity.y < units::GRAVITY * 0.1f) { b2.velocity.y = 0.0f; sleep_step = s; }
            }
        }
        std::printf("with 'if rebound < g h then rest': asleep at step %d after %d contacts\n", sleep_step, contacts);
        CHECK(sleep_step > 0 && b2.velocity.y == 0.0f, "ball sleeps");
        CHECK(sleep_step == 46 && contacts == 5, "sleeps at step 46 after 5 contacts");
    }

    example("11.22", "Stiff springs and substeps");
    {
        const double w = 150, dt = 1.0 / 60.0;
        auto amplitude = [&](int substeps, double* max_x) {
            State s{ 1, 0 };
            *max_x = 0;
            const double hs = dt / substeps;
            for (int f = 0; f < 60 * substeps; ++f) {
                s = se.step(s, hs, w * w);
                *max_x = std::max(*max_x, std::fabs(s.x));
            }
            return std::fabs(s.x);
        };
        double m1 = 0, m2 = 0;
        amplitude(1, &m1);
        amplitude(2, &m2);
        const double bound2 = 1 / std::sqrt(1 - (w * dt / 2) * (w * dt / 2) / 4);
        std::printf("w = 150 rad/s at 60 Hz: h w = %.2f, rho = %.4f, max|x| over 1 s = %.2e\n", w * dt,
                    spectral_radius(se, w * dt, 1), m1);
        std::printf("2 substeps: h w = %.3f, max|x| over 1 s = %.4f (bound 1/sqrt(1 - (h w)^2/4) = %.4f)\n",
                    w * dt / 2, m2, bound2);
        CHECK_CLOSE(spectral_radius(se, 2.5, 1), 4.0, 1e-12, "rho(2.5) = 4");
        CHECK(m1 > 1e35 && m1 < 1e37, "explodes like 4^60");
        CHECK(m2 <= bound2 + 1e-12 && m2 > 0.99 * bound2, "bounded at 2 substeps");
        CHECK_CLOSE(bound2, 1.2810, 1e-4, "bound 1.2810");
    }

    /* ===================================================================
     * Exercise answers (not quoted in the chapter)
     * ================================================================= */
    std::printf("\n--- Exercise answers\n");
    {
        /* 11.1: corner contact */
        const AABB a{ { 0, 0 }, { 2, 2 } }, c{ { 2, 2 }, { 3, 3 } };
        CHECK(!aabb_overlap(a, c), "Ex 11.1 corner contact is not an overlap");
        /* 11.2: tie goes to the y axis */
        const AABB b{ { 1.9f, 1.9f }, { 4, 4 } };
        const Vec2 p = aabb_penetration(a, b);
        std::printf("Ex 11.2: aabb_penetration = (%.2f, %.2f)\n", p.x, p.y);
        CHECK(p.x == 0.0f && std::fabs(p.y + 0.1f) < 1e-6f, "Ex 11.2 tie pushes along y");
        /* 11.4: circle penetration depth */
        const CircleShape bomb{ { 0, 0 }, 3.0f }, crate{ { 4, 0 }, 1.5f };
        const Vec2 d = crate.center - bomb.center;
        const float depth = bomb.radius + crate.radius - d.length();
        std::printf("Ex 11.4: depth %.2f along (%.0f, %.0f)\n", depth, d.normalized().x, d.normalized().y);
        CHECK(depth == 0.5f, "Ex 11.4 depth 0.5");
        /* 11.5: int overflow threshold */
        CHECK(46340LL * 46340 <= INT_MAX && 46341LL * 46341 > INT_MAX, "Ex 11.5 46341^2 > INT_MAX");
        /* 11.6: zero-radius circle inside a box */
        const CircleShape point{ { 1, 1 }, 0.0f };
        CHECK(!circle_vs_aabb(point, a), "Ex 11.6 r = 0 inside the box reports no hit");
        /* 11.7: explicit Euler closed form after 13 steps */
        {
            Body e{ { 0, 10 }, { 0, 0 } };
            for (int i = 0; i < 13; ++i) integrate_explicit(e, Vec2{ 0, -units::GRAVITY }, 0.1f);
            std::printf("Ex 11.7: explicit y13 = %.4f, closed form %.4f\n", e.position.y, 10 - 9.81 * 0.01 * 78);
            CHECK_CLOSE(e.position.y, 10 - 9.81 * 0.01 * 13 * 12 / 2, 1e-5, "Ex 11.7 n(n-1)/2");
        }
        /* 11.8: 60 Hz bounce step */
        {
            Body ball{ { 0, 10 }, { 0, 0 } };
            int step = 0;
            for (int s = 1; s <= 200 && !step; ++s) {
                integrate(ball, Vec2{ 0, -units::GRAVITY }, 1.0f / 60.0f);
                if (ball.position.y < 0) step = s;
            }
            std::printf("Ex 11.8: floor reached in step %d (t = %.4f s)\n", step, step / 60.0);
            CHECK(step == 86, "Ex 11.8 step 86");
        }
        /* 11.9: the old 12-step loop's last pair */
        {
            Body ball{ { 0, 10 }, { 0, 0 } };
            int bounces = 0;
            for (int s = 0; s < 12; ++s) bk::ball_step(ball, 0.1f, 0.6f, &bounces);
            std::printf("Ex 11.9: after 12 steps (%.2f, %.2f), bounces %d\n", ball.position.y, ball.velocity.y, bounces);
            CHECK(bounces == 0 && std::fabs(ball.position.y - 2.35f) < 0.005f && std::fabs(ball.velocity.y + 11.77f) < 0.005f,
                  "Ex 11.9 (2.35, -11.77)");
        }
        /* 11.11: energy doubling */
        {
            State s{ 1, 0 };
            int n = 0;
            while (energy(s, 1) < 2 * e0) { s = ee.step(s, 0.1, 1); ++n; }
            std::printf("Ex 11.11: energy doubles after %d steps (ln 2 / ln 1.01 = %.2f)\n", n, std::log(2.0) / std::log(1.01));
            CHECK(n == 70, "Ex 11.11 70 steps");
        }
        /* 11.12: 120 Hz */
        CHECK_CLOSE(2 * 120.0, 240, 0, "Ex 11.12");
        CHECK_CLOSE(240 / (2 * kPi), 38.197, 1e-4, "Ex 11.12 38.2 Hz");
        /* 11.13: A^T Q A = Q for semi-implicit Euler */
        {
            const double hh = 0.37, w2 = 2.3;
            const Mat2 A = matrix_of(se, hh, w2);
            const double q11 = w2, q12 = -hh * w2 / 2, q22 = 1;
            /* (A^T Q A)_ij */
            const double r11 = A.a * (q11 * A.a + q12 * A.c) + A.c * (q12 * A.a + q22 * A.c);
            const double r12 = A.a * (q11 * A.b + q12 * A.d) + A.c * (q12 * A.b + q22 * A.d);
            const double r22 = A.b * (q11 * A.b + q12 * A.d) + A.d * (q12 * A.b + q22 * A.d);
            CHECK(std::fabs(r11 - q11) < 1e-12 && std::fabs(r12 - q12) < 1e-12 && std::fabs(r22 - q22) < 1e-12,
                  "Ex 11.13 A^T Q A = Q");
        }
        /* 11.14: band at h = 0.05 */
        {
            const double hh = 0.05;
            State s{ 1, 0 };
            double mx = -1, mn = 1;
            for (int i = 0; i < 20000; ++i) {
                s = se.step(s, hh, 1);
                const double rel = energy(s, 1) / e0 - 1;
                mx = std::max(mx, rel);
                mn = std::min(mn, rel);
            }
            std::printf("Ex 11.14: band [%.4e, %.4e]\n", mn, mx);
            CHECK(std::fabs(mx - hh / (2 - hh)) < 1e-4 * mx && std::fabs(mn + hh / (2 + hh)) < 1e-4 * mx,
                  "Ex 11.14 band h/(2-h), -h/(2+h)");
            CHECK_CLOSE(hh / (2 - hh), 0.025641, 1e-5, "0.02564");
            CHECK_CLOSE(hh / (2 + hh), 0.024390, 1e-5, "0.02439");
        }
        /* 11.16: unnormalized axes */
        {
            const Polygon ta({ { 0, 0 }, { 2, 0 }, { 0, 2 } });
            const Polygon tb({ { 1.2, 1.2 }, { 3, 1 }, { 1, 3 } });
            const double o_norm = sat(ta, tb).first, o_raw = sat(ta, tb, false).first;
            std::printf("Ex 11.16: normalized %.4f, raw %.4f\n", o_norm, o_raw);
            CHECK((o_norm < 0) == (o_raw < 0), "Ex 11.16 same verdict");
            CHECK(std::fabs(o_raw - o_norm) > 0.05, "Ex 11.16 different depth");
        }
        /* 11.19: hull vertex count n + m */
        CHECK(st.hull_n_plus_m == st.pairs, "Ex 11.19 n + m vertices in every pair");
        /* 11.20: capsule vs polygon with the same gjk */
        {
            std::mt19937 rng(11);
            std::uniform_real_distribution<double> u(-2.5, 2.5);
            int pairs = 0, agree = 0;
            for (int t = 0; t < 2000; ++t) {
                Polygon poly = random_polygon(rng);
                const V2 a{ u(rng), u(rng) }, b{ u(rng), u(rng) };
                const double r = 0.1 + std::fabs(u(rng)) * 0.2;
                const Capsule cap(a, b, r);
                const double dist = segment_polygon_distance(a, b, poly);
                if (std::fabs(dist - r) < 1e-6) continue;
                int it = 0;
                ++pairs;
                agree += gjk(cap, poly, &it) == (dist < r);
            }
            std::printf("Ex 11.20: capsule vs polygon, GJK agrees on %d/%d\n", agree, pairs);
            CHECK(agree == pairs && pairs > 1900, "Ex 11.20 capsule GJK");
        }
        /* 11.23: max speed without tunnelling */
        CHECK_CLOSE((0.2 + 0.5) * 60, 42, 1e-12, "Ex 11.23 42 units/s");
        /* 11.24: TOI */
        {
            const auto hit = sweep_aabb(AABB{ { 0, 0 }, { 1, 1 } }, { 6, 6 }, AABB{ { 4, 5 }, { 8, 8 } });
            std::printf("Ex 11.24: t = %.4f, normal (%.0f, %.0f)\n", hit ? hit->t : -1.0f, hit ? hit->normal.x : 0.0f,
                        hit ? hit->normal.y : 0.0f);
            CHECK(hit && std::fabs(hit->t - 2.0f / 3.0f) < 1e-6f && hit->normal.y == -1.0f, "Ex 11.24 t = 2/3, -y face");
        }
        /* Example 11.20 prose: moving by (8, -4), the y slab of the fattened target [4,9]x[1,9]
         * is occupied only for t in [-2.25, -0.25], so the latest entry (x, 0.5) follows the exit. */
        {
            const float ylo = (1.0f - 0.0f) / -4.0f, yhi = (9.0f - 0.0f) / -4.0f;
            const float x_enter = (4.0f - 0.0f) / 8.0f;
            std::printf("Ex 11.20 prose: moving (8, -4): y slab t in [%.2f, %.2f], x entry %.2f\n", yhi, ylo, x_enter);
            CHECK(yhi == -2.25f && ylo == -0.25f && x_enter == 0.5f && x_enter > ylo, "Ex 11.20 miss: entry after exit");
        }
        /* 11.25: jitter fixed point at 60 Hz */
        {
            const double vstar = 0.6 * 9.81 / 60 / 1.6;
            Body ball{ { 0, 1 }, { 0, 0 } };
            int bounces = 0;
            for (int s = 0; s < 3000; ++s) bk::ball_step(ball, 1.0f / 60.0f, 0.6f, &bounces);
            std::printf("Ex 11.25: v* = %.4f, simulated %.4f\n", vstar, ball.velocity.y);
            CHECK_CLOSE(ball.velocity.y, vstar, 1e-5, "Ex 11.25 fixed point");
            CHECK_CLOSE(vstar, 0.0613, 1e-3, "Ex 11.25 0.0613");
        }
        /* 11.26: substeps for w = 400 */
        {
            int k = 1;
            while (400.0 / 60.0 / k >= 2) ++k;
            CHECK(k == 4, "Ex 11.26 four substeps");
        }
    }

    return book_finish(11);
}
