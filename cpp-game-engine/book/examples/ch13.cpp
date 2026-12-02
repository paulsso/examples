/* ============================================================================
 * ch13.cpp - worked examples for Chapter 13 of the book: Pathfinding and AI.
 *
 * Every ```text block in book/13-pathfinding-ai.md is printed by this
 * program, and every number the chapter states is checked here with
 * CHECK/CHECK_CLOSE against an independent value (a hand count, a second
 * algorithm, or a closed form). The course's own code (GridPos,
 * find_path_astar, Guard, Grid<T>, Vec2) is reused by including main.cpp.
 *
 * Built by `make book-check CH=13` with -std=c++20 -Wall -Wextra -pedantic
 * -O1 plus AddressSanitizer and UBSan. Every random number comes from a
 * seeded std::mt19937; nothing timed is printed.
 * Platform assumed by the text: x86-64 Linux, GCC 13, libstdc++.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <cstdlib>
#include <deque>
#include <limits>
#include <type_traits>
#include <variant>
#include "book_check.h"

/* ---- shared helpers ------------------------------------------------------ */

/* The course demo's map: 10x6, a wall in column 5 from row 0 to row 3. */
static Grid<int> make_demo_map()
{
    Grid<int> map(10, 6, 0);
    for (int y = 0; y < 4; y++) map.at(5, y) = 1;
    return map;
}

static void print_map_with_path(const Grid<int>& map, const std::vector<GridPos>& path,
                                GridPos start, GridPos goal)
{
    Grid<char> view(map.width(), map.height(), '.');
    for (int y = 0; y < map.height(); y++)
        for (int x = 0; x < map.width(); x++)
            if (map.at(x, y) != 0) view.at(x, y) = '#';
    for (const GridPos& p : path) view.at(p.x, p.y) = '*';
    view.at(start.x, start.y) = 'S';
    view.at(goal.x, goal.y) = 'G';
    for (int y = 0; y < view.height(); y++) {
        std::printf("  ");
        for (int x = 0; x < view.width(); x++) std::printf("%c", view.at(x, y));
        std::printf("\n");
    }
}

static const int DX[4] = { 1, -1, 0, 0 };
static const int DY[4] = { 0, 0, 1, -1 };

/* Breadth-first search on a 0/1 grid. Returns distances (-1 = unreached). */
struct BfsResult {
    std::vector<int> dist;
    std::vector<int> came_from;
    long pushes = 0;
};

static BfsResult bfs(const Grid<int>& map, GridPos src, bool mark_on_push = true)
{
    const int w = map.width(), h = map.height();
    const std::size_t n = static_cast<std::size_t>(w) * static_cast<std::size_t>(h);
    BfsResult r;
    r.dist.assign(n, -1);
    r.came_from.assign(n, -1);
    std::vector<char> done(n, 0);
    auto index = [w](int x, int y) { return static_cast<std::size_t>(y * w + x); };
    std::queue<std::pair<int, int>> frontier;          /* (tile index, distance) */
    r.dist[index(src.x, src.y)] = 0;
    frontier.emplace(static_cast<int>(index(src.x, src.y)), 0);
    r.pushes = 1;
    while (!frontier.empty()) {
        auto [cur, d] = frontier.front();
        frontier.pop();
        if (!mark_on_push) {
            if (done[static_cast<std::size_t>(cur)]) continue;
            done[static_cast<std::size_t>(cur)] = 1;
            r.dist[static_cast<std::size_t>(cur)] = d;
        }
        const int x = cur % w, y = cur / w;
        for (int k = 0; k < 4; k++) {
            const int nx = x + DX[k], ny = y + DY[k];
            if (!map.in_bounds(nx, ny) || map.at(nx, ny) != 0) continue;
            const std::size_t ni = index(nx, ny);
            if (mark_on_push) {
                if (r.dist[ni] != -1) continue;
                r.dist[ni] = d + 1;
                r.came_from[ni] = cur;
            } else if (done[ni]) {
                continue;
            }
            frontier.emplace(static_cast<int>(ni), d + 1);
            r.pushes++;
        }
    }
    return r;
}

/* Bellman-Ford on a 0/1 grid with per-tile entry costs: the slow, simple,
 * independent check for Dijkstra. cost[i] = 0 means wall. */
static std::vector<int> bellman_ford_tiles(const std::vector<int>& cost, int w, int h, int src)
{
    const int INF = 1 << 29;
    std::vector<int> d(cost.size(), INF);
    d[static_cast<std::size_t>(src)] = 0;
    for (bool changed = true; changed;) {
        changed = false;
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                const std::size_t i = static_cast<std::size_t>(y * w + x);
                if (d[i] == INF) continue;
                for (int k = 0; k < 4; k++) {
                    const int nx = x + DX[k], ny = y + DY[k];
                    if (nx < 0 || ny < 0 || nx >= w || ny >= h) continue;
                    const std::size_t j = static_cast<std::size_t>(ny * w + nx);
                    if (cost[j] == 0) continue;
                    if (d[i] + cost[j] < d[j]) { d[j] = d[i] + cost[j]; changed = true; }
                }
            }
    }
    return d;
}

/* Dijkstra on per-tile entry costs (0 = wall). Returns the path's cost and
 * the path itself. */
struct TilePath {
    int cost = -1;
    std::vector<GridPos> path;
};

static TilePath dijkstra_tiles(const std::vector<int>& cost, int w, int h, GridPos s, GridPos g)
{
    const int INF = 1 << 29;
    const std::size_t n = cost.size();
    std::vector<int> dist(n, INF), came(n, -1);
    using E = std::pair<int, int>;                     /* (distance, tile) */
    std::priority_queue<E, std::vector<E>, std::greater<E>> open;
    const int si = s.y * w + s.x, gi = g.y * w + g.x;
    dist[static_cast<std::size_t>(si)] = 0;
    open.emplace(0, si);
    while (!open.empty()) {
        auto [d, u] = open.top();
        open.pop();
        if (d > dist[static_cast<std::size_t>(u)]) continue;   /* stale */
        if (u == gi) break;
        const int x = u % w, y = u / w;
        for (int k = 0; k < 4; k++) {
            const int nx = x + DX[k], ny = y + DY[k];
            if (nx < 0 || ny < 0 || nx >= w || ny >= h) continue;
            const int v = ny * w + nx;
            const int c = cost[static_cast<std::size_t>(v)];
            if (c == 0) continue;
            if (d + c < dist[static_cast<std::size_t>(v)]) {
                dist[static_cast<std::size_t>(v)] = d + c;
                came[static_cast<std::size_t>(v)] = u;
                open.emplace(d + c, v);
            }
        }
    }
    TilePath r;
    if (dist[static_cast<std::size_t>(gi)] == INF) return r;
    r.cost = dist[static_cast<std::size_t>(gi)];
    for (int cur = gi; cur != -1; cur = came[static_cast<std::size_t>(cur)])
        r.path.push_back({ cur % w, cur / w });
    std::reverse(r.path.begin(), r.path.end());
    return r;
}

/* The random 96x96 test map of THEORY.md: 25% walls, mt19937 seed 3. */
static std::vector<int> make_random_grid(int w, int h, unsigned seed, double p_wall)
{
    std::vector<int> grid(static_cast<std::size_t>(w * h));
    std::mt19937 rng(seed);
    std::bernoulli_distribution wall(p_wall);
    for (auto& c : grid) c = wall(rng);
    grid[0] = grid[grid.size() - 1] = 0;
    return grid;
}

/* A* with statistics, closed set and lazy deletion (THEORY.md's search, plus
 * counters and an optional tie-break on g). The open set holds
 * (f, tiebreak, x, y); tiebreak 0 reproduces THEORY.md's (f, x, y) order. */
enum class Tie { None, HighG, LowG };

struct SearchStats {
    int cost = -1;
    long expanded = 0;
    long pushes = 0;
    long pops = 0;
    long stale = 0;
    long left_in_heap = 0;
};

using Entry = std::tuple<double, int, int, int>;

struct UnitCost {
    int operator()(std::size_t, std::size_t) const { return 1; }
};

template <typename H, typename C = UnitCost>
static SearchStats astar_stats(const std::vector<int>& grid, int w, int h, int sx, int sy,
                               int gx, int gy, H heur, Tie tie = Tie::None,
                               C cost = {})
{
    const int INF = 1 << 29;
    std::vector<int> g(static_cast<std::size_t>(w * h), INF);
    std::vector<char> closed(static_cast<std::size_t>(w * h), 0);
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> open;
    auto idx = [w](int x, int y) { return static_cast<std::size_t>(y * w + x); };
    auto tb = [tie](int gv) { return tie == Tie::HighG ? -gv : tie == Tie::LowG ? gv : 0; };
    SearchStats r;
    g[idx(sx, sy)] = 0;
    open.emplace(heur(sx, sy, gx, gy), tb(0), sx, sy);
    r.pushes = 1;
    while (!open.empty()) {
        auto [f, t, x, y] = open.top();
        open.pop();
        r.pops++;
        if (closed[idx(x, y)]) { r.stale++; continue; }
        closed[idx(x, y)] = 1;
        ++r.expanded;
        if (x == gx && y == gy) { r.cost = g[idx(x, y)]; break; }
        for (int k = 0; k < 4; ++k) {
            int nx = x + DX[k], ny = y + DY[k];
            if (nx < 0 || ny < 0 || nx >= w || ny >= h || grid[idx(nx, ny)]) continue;
            const int c = cost(idx(x, y), idx(nx, ny));
            if (g[idx(x, y)] + c < g[idx(nx, ny)]) {
                g[idx(nx, ny)] = g[idx(x, y)] + c;
                open.emplace(g[idx(nx, ny)] + heur(nx, ny, gx, gy), tb(g[idx(nx, ny)]), nx, ny);
                r.pushes++;
            }
        }
        (void)f;
        (void)t;
    }
    r.left_in_heap = static_cast<long>(open.size());
    return r;
}

static double h_zero(int, int, int, int) { return 0.0; }
static double h_manhattan(int x, int y, int gx, int gy)
{
    return double(std::abs(x - gx) + std::abs(y - gy));
}
static double h_euclid(int x, int y, int gx, int gy)
{
    const double dx = x - gx, dy = y - gy;
    return std::sqrt(dx * dx + dy * dy);
}
static double h_octile(int x, int y, int gx, int gy)
{
    const double dx = std::abs(x - gx), dy = std::abs(y - gy);
    return std::max(dx, dy) + (std::sqrt(2.0) - 1.0) * std::min(dx, dy);
}

/* A resumable A* search: the open set, g and closed live in the object, and
 * step(budget) expands at most `budget` nodes before returning. */
class SlicedAStar {
public:
    SlicedAStar(const std::vector<int>& grid, int w, int h, int sx, int sy, int gx, int gy)
        : grid_(grid), w_(w), h_(h), gx_(gx), gy_(gy),
          g_(static_cast<std::size_t>(w * h), 1 << 29),
          closed_(static_cast<std::size_t>(w * h), 0)
    {
        g_[idx(sx, sy)] = 0;
        open_.emplace(h_manhattan(sx, sy, gx, gy), 0, sx, sy);
    }

    /* Returns true when the search has finished (found or exhausted). */
    bool step(long budget)
    {
        long spent = 0;
        while (!open_.empty() && spent < budget) {
            auto [f, t, x, y] = open_.top();
            open_.pop();
            (void)f;
            (void)t;
            if (closed_[idx(x, y)]) continue;
            closed_[idx(x, y)] = 1;
            ++expanded_;
            ++spent;
            if (x == gx_ && y == gy_) { cost_ = g_[idx(x, y)]; done_ = true; return true; }
            for (int k = 0; k < 4; ++k) {
                int nx = x + DX[k], ny = y + DY[k];
                if (nx < 0 || ny < 0 || nx >= w_ || ny >= h_ || grid_[idx(nx, ny)]) continue;
                if (g_[idx(x, y)] + 1 < g_[idx(nx, ny)]) {
                    g_[idx(nx, ny)] = g_[idx(x, y)] + 1;
                    open_.emplace(g_[idx(nx, ny)] + h_manhattan(nx, ny, gx_, gy_), 0, nx, ny);
                }
            }
        }
        if (open_.empty()) done_ = true;
        return done_;
    }

    int cost() const { return cost_; }
    long expanded() const { return expanded_; }

private:
    std::size_t idx(int x, int y) const { return static_cast<std::size_t>(y * w_ + x); }

    const std::vector<int>& grid_;
    int w_, h_, gx_, gy_;
    std::vector<int> g_;
    std::vector<char> closed_;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> open_;
    long expanded_ = 0;
    int cost_ = -1;
    bool done_ = false;
};

/* Hysteresis: THEORY.md's Schmitt-trigger counter, and a second method that
 * builds the state sequence first and counts changes afterwards. */
static int count_transitions(const std::vector<double>& dist, double enter, double leave)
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

static int count_transitions_by_sequence(const std::vector<double>& dist, double enter, double leave)
{
    std::vector<bool> states;
    bool s = false;
    for (double d : dist) {
        s = s ? !(d >= leave) : (d < enter);
        states.push_back(s);
    }
    int changes = 0;
    bool prev = false;
    for (bool b : states) { changes += (b != prev); prev = b; }
    return changes;
}

static std::vector<double> hover_signal(double centre, double amplitude, double sigma, unsigned seed,
                                        int n = 600)
{
    std::vector<double> dist;
    std::mt19937 nrng(seed);
    std::normal_distribution<double> noise(0, sigma);
    for (int t = 0; t < n; ++t) dist.push_back(centre + amplitude * std::sin(t * 0.02) + noise(nrng));
    return dist;
}

/* Two FSM decision rules on a distance signal (no movement): the course
 * Guard's single thresholds, and a guard with a hysteresis band on each. */
static GuardState decide_plain(GuardState, float d)
{
    if (d > 6.0f) return GuardState::Patrol;
    if (d > 1.5f) return GuardState::Chase;
    return GuardState::Attack;
}

class HysteresisGuard {
public:
    /* Chase when d < 6, give up when d > 7; attack when d < 1.5, stop
     * attacking when d > 2. */
    GuardState update(float d)
    {
        switch (state_) {
        case GuardState::Patrol:
            if (d < 1.5f) state_ = GuardState::Attack;
            else if (d < 6.0f) state_ = GuardState::Chase;
            break;
        case GuardState::Chase:
            if (d < 1.5f) state_ = GuardState::Attack;
            else if (d > 7.0f) state_ = GuardState::Patrol;
            break;
        case GuardState::Attack:
            if (d > 7.0f) state_ = GuardState::Patrol;
            else if (d > 2.0f) state_ = GuardState::Chase;
            break;
        }
        return state_;
    }

private:
    GuardState state_ = GuardState::Patrol;
};

/* The guard as a std::variant of state types, each with its own data. */
namespace vfsm {
struct Patrol { int waypoint = 0; };
struct Chase { int ticks = 0; };
struct Attack { int swings = 0; };
using State = std::variant<Patrol, Chase, Attack>;

/* One tick: returns the next state. Each overload sees only its own data. */
struct Tick {
    float d;
    State operator()(Patrol p) const
    {
        if (d <= 6.0f) return Chase{};
        return Patrol{ (p.waypoint + 1) % 4 };
    }
    State operator()(Chase c) const
    {
        if (d > 6.0f) return Patrol{};
        if (d <= 1.5f) return Attack{};
        return Chase{ c.ticks + 1 };
    }
    State operator()(Attack a) const
    {
        if (d > 6.0f) return Patrol{};
        if (d > 1.5f) return Chase{};
        return Attack{ a.swings + 1 };
    }
};

static const char* name(const State& s)
{
    static const char* const names[] = { "Patrol", "Chase", "Attack" };
    return names[s.index()];
}
} // namespace vfsm

/* ========================================================================= */

int main()
{
    const Grid<int> demo = make_demo_map();
    const GridPos start{ 1, 1 };
    const GridPos goal{ 8, 1 };

    /* ---- 13.1 Graphs and BFS ------------------------------------------- */
    {
        example("13.1", "GridPos, Vec2 and the tile index");
        std::printf("sizeof(GridPos) %zu, alignof %zu; sizeof(Vec2) %zu, alignof %zu\n",
                    sizeof(GridPos), alignof(GridPos), sizeof(Vec2), alignof(Vec2));
        std::printf("GridPos is an aggregate: %s; GridPos{} = (%d, %d)\n",
                    std::is_aggregate_v<GridPos> ? "yes" : "no", GridPos{}.x, GridPos{}.y);
        const int w = demo.width();
        const int i = goal.y * w + goal.x;
        std::printf("10x6 map: tile (8, 1) -> index %d -> (%d, %d)\n", i, i % w, i / w);
        CHECK(sizeof(GridPos) == 2 * sizeof(int) && alignof(GridPos) == alignof(int), "GridPos layout");
        CHECK(sizeof(Vec2) == 2 * sizeof(float), "Vec2 layout");
        CHECK(std::is_aggregate_v<GridPos>, "aggregate");
        CHECK(i == 18 && i % w == 8 && i / w == 1, "index round trip");
        CHECK(!(std::is_convertible_v<Vec2, GridPos>) && !(std::is_convertible_v<GridPos, Vec2>),
              "no conversion between the two coordinate types");
    }
    {
        example("13.2", "The demo map as a graph");
        int open = 0, degree_sum = 0, horiz = 0, vert = 0;
        for (int y = 0; y < demo.height(); y++)
            for (int x = 0; x < demo.width(); x++) {
                if (demo.at(x, y) != 0) continue;
                open++;
                for (int k = 0; k < 4; k++) {
                    int nx = x + DX[k], ny = y + DY[k];
                    if (demo.in_bounds(nx, ny) && demo.at(nx, ny) == 0) degree_sum++;
                }
                if (demo.in_bounds(x + 1, y) && demo.at(x + 1, y) == 0) horiz++;
                if (demo.in_bounds(x, y + 1) && demo.at(x, y + 1) == 0) vert++;
            }
        std::printf("tiles %d, walls %d, open (vertices) %d\n",
                    demo.width() * demo.height(), demo.width() * demo.height() - open, open);
        std::printf("edges: horizontal %d + vertical %d = %d; sum of degrees %d = 2 x %d\n",
                    horiz, vert, horiz + vert, degree_sum, degree_sum / 2);
        CHECK(open == 56, "56 open tiles");
        CHECK(horiz == 4 * 7 + 2 * 9, "horizontal edges by hand");
        CHECK(vert == 9 * 5 + 1, "vertical edges by hand");
        CHECK(degree_sum == 2 * (horiz + vert), "handshake lemma");
        CHECK(horiz + vert == 92, "92 edges");
    }
    BfsResult from_start = bfs(demo, start);
    {
        example("13.3", "BFS distances from S");
        const int w = demo.width();
        for (int y = 0; y < demo.height(); y++) {
            std::printf(" ");
            for (int x = 0; x < w; x++) {
                int d = from_start.dist[static_cast<std::size_t>(y * w + x)];
                if (demo.at(x, y) != 0) std::printf("  #");
                else std::printf("%3d", d);
            }
            std::printf("\n");
        }
        int reached = 0, far = 0;
        for (int d : from_start.dist) { if (d >= 0) reached++; far = std::max(far, d); }
        const int dg = from_start.dist[static_cast<std::size_t>(goal.y * w + goal.x)];
        std::printf("reached %d tiles; distance to G (8, 1) = %d; farthest tile %d steps\n",
                    reached, dg, far);
        CHECK(reached == 56, "BFS reaches every open tile");
        CHECK(dg == 3 + 7 + 3, "down 3, across 7, up 3");
        CHECK(from_start.pushes == 56, "each tile enters the queue once");
        /* independent: Bellman-Ford with unit costs */
        std::vector<int> unit(60, 1);
        for (int y = 0; y < 4; y++) unit[static_cast<std::size_t>(y * w + 5)] = 0;
        std::vector<int> bf = bellman_ford_tiles(unit, w, 6, start.y * w + start.x);
        bool same = true;
        for (std::size_t k = 0; k < bf.size(); k++)
            if (unit[k] != 0 && bf[k] != from_start.dist[k]) same = false;
        CHECK(same, "BFS distances equal Bellman-Ford distances");
        CHECK(far == bf[static_cast<std::size_t>(0 * w + 9)] && far == 15, "farthest is (9,0) at 15");
    }
    {
        example("13.4", "BFS layers and the reconstructed path");
        std::vector<int> layer(16, 0);
        for (int d : from_start.dist) if (d >= 0) layer[static_cast<std::size_t>(d)]++;
        std::printf("layer sizes:");
        int total = 0;
        for (int c : layer) { std::printf(" %d", c); total += c; }
        std::printf("  (sum %d)\n", total);
        const int w = demo.width();
        std::vector<GridPos> path;
        for (int cur = goal.y * w + goal.x; cur != -1;
             cur = from_start.came_from[static_cast<std::size_t>(cur)])
            path.push_back({ cur % w, cur / w });
        std::reverse(path.begin(), path.end());
        std::printf("path: %zu tiles, %zu steps\n", path.size(), path.size() - 1);
        print_map_with_path(demo, path, start, goal);
        CHECK(total == 56, "layers partition the reachable tiles");
        CHECK(layer[0] == 1 && layer[1] == 4, "S has four open neighbours");
        CHECK(path.size() == 14, "14 tiles");
        bool unit_steps = true;
        for (std::size_t k = 1; k < path.size(); k++)
            if (std::abs(path[k].x - path[k - 1].x) + std::abs(path[k].y - path[k - 1].y) != 1)
                unit_steps = false;
        CHECK(unit_steps, "consecutive path tiles are neighbours");
        std::vector<GridPos> course = find_path_astar(demo, start, goal);
        CHECK(course.size() == path.size(), "BFS path as short as the course A* path");
    }
    {
        example("13.5", "A distance field from G guides every agent");
        BfsResult field = bfs(demo, goal);
        const int w = demo.width();
        for (int y = 0; y < demo.height(); y++) {
            std::printf(" ");
            for (int x = 0; x < w; x++) {
                if (demo.at(x, y) != 0) std::printf("  #");
                else std::printf("%3d", field.dist[static_cast<std::size_t>(y * w + x)]);
            }
            std::printf("\n");
        }
        const GridPos agents[] = { { 1, 1 }, { 0, 5 }, { 3, 0 }, { 9, 4 } };
        for (GridPos a : agents) {
            int steps = 0;
            GridPos p = a;
            while (!(p.x == goal.x && p.y == goal.y)) {
                const int here = field.dist[static_cast<std::size_t>(p.y * w + p.x)];
                GridPos best = p;
                for (int k = 0; k < 4; k++) {
                    int nx = p.x + DX[k], ny = p.y + DY[k];
                    if (!demo.in_bounds(nx, ny) || demo.at(nx, ny) != 0) continue;
                    if (field.dist[static_cast<std::size_t>(ny * w + nx)] == here - 1) {
                        best = { nx, ny };
                        break;
                    }
                }
                CHECK(!(best.x == p.x && best.y == p.y), "a downhill neighbour always exists");
                p = best;
                steps++;
            }
            const int expect = field.dist[static_cast<std::size_t>(a.y * w + a.x)];
            const std::vector<GridPos> ap = find_path_astar(demo, a, goal);
            std::printf("agent at (%d, %d): %d steps downhill, A* says %zu\n", a.x, a.y, steps,
                        ap.size() - 1);
            CHECK(steps == expect && ap.size() - 1 == static_cast<std::size_t>(expect),
                  "downhill walk is a shortest path");
        }
        CHECK(field.dist[static_cast<std::size_t>(start.y * w + start.x)] ==
                  from_start.dist[static_cast<std::size_t>(goal.y * w + goal.x)],
              "distance is symmetric on an undirected graph");
    }

    /* ---- 13.2 Dijkstra ------------------------------------------------- */
    {
        example("13.6", "Steps versus cost through a swamp");
        const int w = 10, h = 6;
        std::vector<int> cost(static_cast<std::size_t>(w * h), 1);
        for (int y = 0; y < 4; y++)
            for (int x = 4; x <= 5; x++) cost[static_cast<std::size_t>(y * w + x)] = 5;
        Grid<int> walls(w, h, 0);                     /* BFS ignores costs */
        BfsResult b = bfs(walls, start);
        std::vector<GridPos> bpath;
        for (int cur = goal.y * w + goal.x; cur != -1; cur = b.came_from[static_cast<std::size_t>(cur)])
            bpath.push_back({ cur % w, cur / w });
        std::reverse(bpath.begin(), bpath.end());
        int bcost = 0;
        for (std::size_t k = 1; k < bpath.size(); k++)
            bcost += cost[static_cast<std::size_t>(bpath[k].y * w + bpath[k].x)];
        TilePath dj = dijkstra_tiles(cost, w, h, start, goal);
        auto show = [&](const std::vector<GridPos>& p) {
            Grid<char> view(w, h, '.');
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++)
                    if (cost[static_cast<std::size_t>(y * w + x)] > 1) view.at(x, y) = '~';
            for (GridPos q : p) view.at(q.x, q.y) = '*';
            view.at(start.x, start.y) = 'S';
            view.at(goal.x, goal.y) = 'G';
            for (int y = 0; y < h; y++) {
                std::printf("  ");
                for (int x = 0; x < w; x++) std::printf("%c", view.at(x, y));
                std::printf("\n");
            }
        };
        std::printf("BFS (fewest steps): %zu steps, cost %d\n", bpath.size() - 1, bcost);
        show(bpath);
        std::printf("Dijkstra (least cost): %zu steps, cost %d\n", dj.path.size() - 1, dj.cost);
        show(dj.path);
        std::vector<int> bf = bellman_ford_tiles(cost, w, h, start.y * w + start.x);
        CHECK(bpath.size() - 1 == 7 && bcost == 5 * 1 + 2 * 5, "straight line: 5 dry + 2 swamp");
        CHECK(dj.cost == 13 && dj.path.size() - 1 == 13, "detour: down 3, across 7, up 3");
        CHECK(dj.cost == bf[static_cast<std::size_t>(goal.y * w + goal.x)], "Dijkstra = Bellman-Ford");
    }
    {
        example("13.7", "Dijkstra by hand on five nodes");
        /* A-B 4, A-C 1, C-B 2, B-D 1, C-D 5, D-E 3 (undirected) */
        const char* names = "ABCDE";
        const int W[5][5] = {
            { 0, 4, 1, 0, 0 }, { 4, 0, 2, 1, 0 }, { 1, 2, 0, 5, 0 }, { 0, 1, 5, 0, 3 }, { 0, 0, 0, 3, 0 },
        };
        int dist[5] = { 0, 1 << 29, 1 << 29, 1 << 29, 1 << 29 };
        using E = std::pair<int, int>;
        std::priority_queue<E, std::vector<E>, std::greater<E>> open;
        open.emplace(0, 0);
        int pushes = 1, stale = 0;
        std::string order;
        while (!open.empty()) {
            auto [d, u] = open.top();
            open.pop();
            if (d > dist[u]) {
                std::printf("pop %c@%d  stale (dist[%c] = %d), skip\n", names[u], d, names[u], dist[u]);
                stale++;
                continue;
            }
            std::printf("pop %c@%d  relax:", names[u], d);
            order += names[u];
            for (int v = 0; v < 5; v++) {
                if (W[u][v] == 0) continue;
                if (d + W[u][v] < dist[v]) {
                    dist[v] = d + W[u][v];
                    open.emplace(dist[v], v);
                    pushes++;
                    std::printf(" %c=%d", names[v], dist[v]);
                }
            }
            std::printf("\n");
        }
        std::printf("final: A %d, B %d, C %d, D %d, E %d; %d pushes, %d stale pops\n",
                    dist[0], dist[1], dist[2], dist[3], dist[4], pushes, stale);
        /* independent: Bellman-Ford over the edge list */
        int bf[5] = { 0, 1 << 29, 1 << 29, 1 << 29, 1 << 29 };
        for (int it = 0; it < 4; it++)
            for (int u = 0; u < 5; u++)
                for (int v = 0; v < 5; v++)
                    if (W[u][v] && bf[u] + W[u][v] < bf[v]) bf[v] = bf[u] + W[u][v];
        bool same = true;
        for (int k = 0; k < 5; k++) same = same && bf[k] == dist[k];
        CHECK(same, "Dijkstra = Bellman-Ford");
        CHECK(dist[1] == 3 && dist[3] == 4 && dist[4] == 7, "B 3, D 4, E 7");
        CHECK(order == "ACBDE", "nodes settle in order of distance");
        CHECK(pushes == 7 && stale == 2, "two stale entries: B@4 and D@6");
    }
    {
        example("13.8", "std::priority_queue: max-heap by default, min-heap with std::greater");
        using T3 = std::tuple<int, int, int>;
        const T3 items[] = { { 5, 2, 1 }, { 3, 9, 9 }, { 5, 1, 7 }, { 3, 0, 4 } };
        std::priority_queue<T3> maxq(std::begin(items), std::end(items));
        std::priority_queue<T3, std::vector<T3>, std::greater<T3>> minq(std::begin(items), std::end(items));
        std::vector<T3> got_max, got_min;
        auto print = [](const char* label, auto& q, std::vector<T3>& out) {
            std::printf("%s", label);
            while (!q.empty()) {
                auto [a, b, c] = q.top();
                q.pop();
                out.push_back({ a, b, c });
                std::printf(" (%d,%d,%d)", a, b, c);
            }
            std::printf("\n");
        };
        print("default (std::less):  ", maxq, got_max);
        print("with std::greater<T3>:", minq, got_min);
        std::vector<T3> sorted(std::begin(items), std::end(items));
        std::sort(sorted.begin(), sorted.end());
        CHECK(got_min == sorted, "min-heap pops in sorted order");
        std::reverse(sorted.begin(), sorted.end());
        CHECK(got_max == sorted, "max-heap pops in reverse sorted order");
        CHECK((T3{ 3, 9, 9 } < T3{ 5, 0, 0 }) && (T3{ 5, 1, 7 } < T3{ 5, 2, 1 }), "lexicographic");
    }
    const int RW = 96, RH = 96;
    const std::vector<int> rgrid = make_random_grid(RW, RH, 3, 0.25);
    {
        example("13.9", "Lazy deletion, counted");
        int open_tiles = 0;
        for (int c : rgrid) open_tiles += (c == 0);
        std::vector<int> terrain(rgrid.size());          /* a random number 1..9 per tile */
        std::mt19937 trng(7);
        std::uniform_int_distribution<int> tcost(1, 9);
        for (int& c : terrain) c = tcost(trng);
        auto enter = [&terrain](std::size_t, std::size_t to) { return terrain[to]; };
        auto climb = [&terrain](std::size_t from, std::size_t to) {
            return 1 + std::abs(terrain[to] - terrain[from]);
        };
        std::printf("96x96, 25%% walls: %d open tiles\n", open_tiles);
        struct Run { const char* name; SearchStats s; };
        const Run runs[] = {
            { "Dijkstra, unit costs ", astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_zero) },
            { "A* Manhattan, unit   ", astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_manhattan) },
            { "Dijkstra, enter cost ", astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_zero, Tie::None, enter) },
            { "Dijkstra, climb cost ", astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_zero, Tie::None, climb) },
        };
        for (const Run& r : runs) {
            const SearchStats& d = r.s;
            std::printf("%s pushes %5ld = expanded %5ld + stale %4ld + left %4ld\n", r.name, d.pushes,
                        d.expanded, d.stale, d.left_in_heap);
            CHECK(d.pops == d.expanded + d.stale, "every pop is an expansion or a stale skip");
            CHECK(d.pushes == d.pops + d.left_in_heap, "pushes = pops + leftovers");
            CHECK(d.expanded <= open_tiles, "each tile expanded at most once");
            CHECK(d.pushes <= 1 + 4L * open_tiles, "at most one push per directed edge");
        }
        CHECK(runs[0].s.stale == 0, "unit weights, h = 0: BFS order, no stale entries");
        CHECK(runs[0].s.expanded == 6924 && runs[1].s.expanded == 2505, "same counts as Example 13.14");
        CHECK(open_tiles == RW * RH - std::count(rgrid.begin(), rgrid.end(), 1), "open tiles by count");
        CHECK(runs[3].s.stale == 492 && runs[3].s.pushes == 7414, "climb-cost counts");
        CHECK(runs[2].s.stale == 0, "tile-entry costs: the first relaxation is final");
        CHECK(runs[3].s.stale > 0, "edge-dependent costs create stale entries");
    }
    {
        example("13.10", "Structured bindings copy out of top()");
        using OpenEntry = std::tuple<int, int, int>;
        std::priority_queue<OpenEntry, std::vector<OpenEntry>, std::greater<OpenEntry>> open;
        open.emplace(7, 1, 1);
        open.emplace(9, 2, 1);
        auto [f, x, y] = open.top();      /* copies the element into a hidden object */
        open.pop();                       /* destroys the heap's element, not our copy */
        std::printf("after pop: f %d, x %d, y %d; heap now holds %zu\n", f, x, y, open.size());
        std::printf("sizeof tuple<int,int,int> %zu, tuple<double,int,int> %zu, tuple<double,int,int,int> %zu\n",
                    sizeof(OpenEntry), sizeof(std::tuple<double, int, int>), sizeof(Entry));
        CHECK(f == 7 && x == 1 && y == 1 && open.size() == 1, "copy survives pop");
        CHECK(sizeof(OpenEntry) == 3 * sizeof(int), "three ints, no padding");
        CHECK(sizeof(std::tuple<double, int, int>) == sizeof(double) + 2 * sizeof(int), "16 bytes");
        CHECK(sizeof(Entry) == 24, "double + 3 ints rounds up to a multiple of 8");
        CHECK((std::is_same_v<decltype(open.top()), const OpenEntry&>), "top() returns const&");
    }

    /* ---- 13.3 A* ------------------------------------------------------- */
    {
        example("13.11", "The course's find_path_astar on the demo map");
        std::vector<GridPos> path = find_path_astar(demo, start, goal);
        std::printf("A* found a path of %zu tiles:\n", path.size());
        print_map_with_path(demo, path, start, goal);
        std::vector<GridPos> none = find_path_astar(demo, start, GridPos{ 5, 0 });
        std::vector<GridPos> self = find_path_astar(demo, start, start);
        std::printf("goal inside the wall: %zu tiles; start == goal: %zu tile\n", none.size(), self.size());
        CHECK(path.size() == static_cast<std::size_t>(from_start.dist[18] + 1), "A* = BFS length");
        CHECK(path.front().x == 1 && path.front().y == 1 && path.back().x == 8 && path.back().y == 1,
              "path runs S to G");
        CHECK(none.empty() && self.size() == 1, "edge cases");
    }
    {
        example("13.12", "Reduced costs under Manhattan distance");
        const int w = demo.width();
        auto hm = [&](int x, int y) { return std::abs(x - goal.x) + std::abs(y - goal.y); };
        int zero_edges = 0, two_edges = 0, other = 0;
        for (int y = 0; y < demo.height(); y++)
            for (int x = 0; x < w; x++) {
                if (demo.at(x, y) != 0) continue;
                for (int k = 0; k < 4; k++) {
                    int nx = x + DX[k], ny = y + DY[k];
                    if (!demo.in_bounds(nx, ny) || demo.at(nx, ny) != 0) continue;
                    int rc = 1 - hm(x, y) + hm(nx, ny);
                    if (rc == 0) zero_edges++;
                    else if (rc == 2) two_edges++;
                    else other++;
                }
            }
        std::vector<GridPos> path = find_path_astar(demo, start, goal);
        int true_cost = 0, reduced = 0;
        for (std::size_t k = 1; k < path.size(); k++) {
            true_cost += 1;
            reduced += 1 - hm(path[k - 1].x, path[k - 1].y) + hm(path[k].x, path[k].y);
        }
        std::printf("directed edges: %d with c' = 0, %d with c' = 2, %d other\n", zero_edges,
                    two_edges, other);
        std::printf("path: true cost %d, h(S) %d, h(G) %d, reduced cost %d = %d - %d + %d\n", true_cost,
                    hm(start.x, start.y), hm(goal.x, goal.y), reduced, true_cost, hm(start.x, start.y),
                    hm(goal.x, goal.y));
        CHECK(other == 0, "every reduced cost is 0 or 2");
        CHECK(zero_edges == two_edges && zero_edges + two_edges == 184, "each edge once each way");
        CHECK(reduced == true_cost - hm(start.x, start.y) + hm(goal.x, goal.y), "telescoping sum");
        CHECK(reduced == 2 * 3, "three steps away from G, 2 each");
    }
    {
        example("13.13", "Which heuristics are consistent and admissible?");
        /* true remaining distance from every tile to the goal corner */
        Grid<int> gmap(RW, RH, 0);
        for (int y = 0; y < RH; y++)
            for (int x = 0; x < RW; x++) gmap.at(x, y) = rgrid[static_cast<std::size_t>(y * RW + x)];
        BfsResult to_goal = bfs(gmap, GridPos{ RW - 1, RH - 1 });
        struct Named { const char* name; double (*h)(int, int, int, int); double scale; };
        const Named hs[] = {
            { "zero", h_zero, 1.0 }, { "Euclidean", h_euclid, 1.0 }, { "octile", h_octile, 1.0 },
            { "Manhattan", h_manhattan, 1.0 }, { "2 x Manhattan", h_manhattan, 2.0 },
        };
        long edges = 0;
        for (const Named& n : hs) {
            long inconsistent = 0, inadmissible = 0;
            edges = 0;
            for (int y = 0; y < RH; y++)
                for (int x = 0; x < RW; x++) {
                    if (rgrid[static_cast<std::size_t>(y * RW + x)]) continue;
                    const double hu = n.scale * n.h(x, y, RW - 1, RH - 1);
                    const int td = to_goal.dist[static_cast<std::size_t>(y * RW + x)];
                    if (td >= 0 && hu > td + 1e-9) inadmissible++;
                    for (int k = 0; k < 4; k++) {
                        int nx = x + DX[k], ny = y + DY[k];
                        if (nx < 0 || ny < 0 || nx >= RW || ny >= RH ||
                            rgrid[static_cast<std::size_t>(ny * RW + nx)])
                            continue;
                        edges++;
                        if (hu > 1.0 + n.scale * n.h(nx, ny, RW - 1, RH - 1) + 1e-9) inconsistent++;
                    }
                }
            std::printf("%-14s inconsistent edges %5ld   inadmissible tiles %5ld\n", n.name,
                        inconsistent, inadmissible);
            if (n.scale == 1.0) CHECK(inconsistent == 0 && inadmissible == 0, "%s is consistent", n.name);
            else {
                long reachable = 0;
                for (int td : to_goal.dist) reachable += (td >= 0);
                long all_edges = 0;
                for (int y = 0; y < RH; y++)
                    for (int x = 0; x < RW; x++)
                        for (int k = 0; k < 4; k++) {
                            int nx = x + DX[k], ny = y + DY[k];
                            all_edges += !rgrid[static_cast<std::size_t>(y * RW + x)] && nx >= 0 && ny >= 0 &&
                                         nx < RW && ny < RH && !rgrid[static_cast<std::size_t>(ny * RW + nx)];
                        }
                CHECK(inconsistent * 2 == all_edges, "every edge towards G violates, none away");
                CHECK(inadmissible == reachable - 1, "every reachable tile but G is overestimated");
            }
        }
        std::printf("(%ld directed edges checked)\n", edges);
        CHECK(edges % 2 == 0, "directed edges come in pairs");
    }
    const SearchStats rd = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_zero);
    const SearchStats rm = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_manhattan);
    const SearchStats rw = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1,
                                       [](int x, int y, int gx, int gy) { return 2.0 * h_manhattan(x, y, gx, gy); });
    {
        example("13.14", "Expansions on the 96x96 map");
        std::printf("Dijkstra (h=0)       cost %d, expanded %ld\n", rd.cost, rd.expanded);
        std::printf("A* Manhattan         cost %d, expanded %ld\n", rm.cost, rm.expanded);
        std::printf("weighted A* (2x)     cost %d, expanded %ld\n", rw.cost, rw.expanded);
        std::printf("weighted: cost +%.1f%%, %.1fx fewer expansions than A*, %.1fx fewer than Dijkstra\n",
                    100.0 * (rw.cost - rm.cost) / rm.cost, double(rm.expanded) / rw.expanded,
                    double(rd.expanded) / rw.expanded);
        Grid<int> gmap(RW, RH, 0);
        for (int y = 0; y < RH; y++)
            for (int x = 0; x < RW; x++) gmap.at(x, y) = rgrid[static_cast<std::size_t>(y * RW + x)];
        BfsResult b = bfs(gmap, GridPos{ 0, 0 });
        const int bfs_cost = b.dist.back();
        CHECK(rd.cost == 190 && rm.cost == 190 && rw.cost == 220, "costs 190, 190, 220");
        CHECK(rd.cost == bfs_cost, "Dijkstra = BFS distance");
        CHECK(rd.expanded == 6924 && rm.expanded == 2505 && rw.expanded == 343, "THEORY.md counts");
        CHECK(rw.cost <= 2 * rm.cost, "within the 2x bound");
        CHECK_CLOSE(double(rm.expanded) / rw.expanded, 7.3, 0.01, "7.3x");
        CHECK_CLOSE(double(rd.expanded) / rw.expanded, 20.2, 0.01, "20.2x");
        CHECK(std::lround(100.0 * rm.expanded / rd.expanded) == 36, "A* expands 36% of Dijkstra's nodes");
    }
    {
        example("13.15", "Breaking ties on f");
        std::vector<int> empty(static_cast<std::size_t>(RW * RH), 0);
        const Tie ties[] = { Tie::LowG, Tie::None, Tie::HighG };
        const char* names[] = { "prefer low g ", "by (x, y)    ", "prefer high g" };
        long emp[3], rnd[3];
        int costs_ok = 1;
        for (int k = 0; k < 3; k++) {
            SearchStats e = astar_stats(empty, RW, RH, 0, 0, RW - 1, RH - 1, h_manhattan, ties[k]);
            SearchStats r = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_manhattan, ties[k]);
            emp[k] = e.expanded;
            rnd[k] = r.expanded;
            costs_ok &= (e.cost == 190 && r.cost == 190);
            std::printf("%s  empty grid: expanded %5ld   random grid: expanded %5ld\n", names[k],
                        e.expanded, r.expanded);
        }
        CHECK(costs_ok, "tie-breaking never changes the cost");
        CHECK(emp[0] == RW * RH, "low-g ties expand the whole rectangle");
        CHECK(emp[2] == 191, "high-g ties walk straight down one optimal path");
        CHECK(rnd[2] < rnd[1] && rnd[1] == rnd[0] && rnd[0] == rm.expanded, "high-g ties help on the random grid too");
    }
    {
        example("13.16", "Weighted A*: the speed/quality dial");
        const double ws[] = { 1.0, 1.25, 1.5, 2.0, 3.0, 5.0 };
        const int cstar = rd.cost;
        bool all_fewer = true;
        for (double wgt : ws) {
            SearchStats s = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1,
                                        [wgt](int x, int y, int gx, int gy) { return wgt * h_manhattan(x, y, gx, gy); });
            std::printf("w = %.2f  cost %d (%.3f C*, bound %.2f C*)  expanded %5ld\n", wgt, s.cost,
                        double(s.cost) / cstar, wgt, s.expanded);
            CHECK(s.cost >= cstar && s.cost <= wgt * cstar, "C* <= cost <= w C* at w = %.2f", wgt);
            if (wgt > 1.0) all_fewer = all_fewer && 5 * s.expanded < rm.expanded;
        }
        CHECK(all_fewer, "every w > 1 expands under a fifth of A*'s nodes");
        SearchStats s125 = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1,
                                       [](int x, int y, int gx, int gy) { return 1.25 * h_manhattan(x, y, gx, gy); });
        CHECK(s125.expanded * 7 < rm.expanded && s125.cost * 100 < cstar * 102, "w = 1.25: 1% for seven-fold");
    }

    /* ---- 13.4 Finite state machines ------------------------------------ */
    {
        example("13.17", "The course's Guard");
        std::cout << std::fixed << std::setprecision(1);
        Guard guard;
        const Vec2 player_positions[] = {
            { 10, 0 }, { 5, 0 }, { 3, 0 }, { 1, 0 }, { 0.5f, 0 }, { 9, 0 },
        };
        std::string seq;
        for (Vec2 p : player_positions) {
            std::cout << "player at x = " << p.x << "\n";
            guard.update(p);
            seq += guard_state_name(guard.state())[0];
        }
        std::cout << std::defaultfloat << std::setprecision(6);
        std::cout << "states after each tick: " << seq << "\n";
        CHECK(seq == "PCCAAP", "Patrol, Chase, Chase, Attack, Attack, Patrol");
        CHECK((std::is_same_v<std::underlying_type_t<GuardState>, int>) && sizeof(GuardState) == 4,
              "enum class defaults to int");
    }
    {
        example("13.18", "The same machine as a std::variant");
        const float dists[] = { 10.0f, 5.0f, 2.0f, 1.0f, 1.5f, 7.0f };
        vfsm::State s = vfsm::Patrol{};
        std::string seq;
        GuardState plain = GuardState::Patrol;
        bool agree = true;
        int max_swings = 0;
        for (float d : dists) {
            vfsm::State next = std::visit(vfsm::Tick{ d }, s);
            if (next.index() != s.index()) std::printf("  %s -> %s at d = %.1f\n", vfsm::name(s), vfsm::name(next), d);
            s = next;
            if (const vfsm::Attack* a = std::get_if<vfsm::Attack>(&s)) max_swings = std::max(max_swings, a->swings);
            seq += vfsm::name(s)[0];
            plain = decide_plain(plain, d);
            agree = agree && static_cast<std::size_t>(plain) == s.index();
        }
        std::printf("states: %s; most swings counted in one Attack visit: %d\n", seq.c_str(), max_swings);
        std::printf("sizeof: GuardState %zu, variant<Patrol, Chase, Attack> %zu, variant_npos %s\n",
                    sizeof(GuardState), sizeof(vfsm::State),
                    std::variant_npos == static_cast<std::size_t>(-1) ? "== size_t(-1)" : "?");
        CHECK(seq == "PCCAAP", "same sequence as the Guard");
        CHECK(max_swings == 1, "Attack entered with 0 swings, one more tick makes 1");
        CHECK(agree, "variant FSM agrees with the threshold rule");
        CHECK(sizeof(vfsm::State) == 8, "4-byte payload + index, rounded to alignment 4");
        CHECK(sizeof(vfsm::State) >= sizeof(int) + 1, "payload plus a discriminator");
    }
    {
        example("13.19", "Chatter at a single threshold");
        std::vector<double> dist = hover_signal(6.0, 0.8, 0.15, 5);
        const int plain = count_transitions(dist, 6.0, 6.0);
        const int hyst = count_transitions(dist, 5.5, 6.5);
        std::printf("player hovering near 6 m (noisy): Patrol<->Chase transitions %d with one threshold, "
                    "%d with enter<5.5 / leave>6.5\n", plain, hyst);
        int clean_crossings = 0;
        for (int t = 1; t < 600; t++)
            clean_crossings += (std::sin((t - 1) * 0.02) < 0) != (std::sin(t * 0.02) < 0);
        std::printf("noise-free signal crosses 6 m %d times in 600 ticks\n", clean_crossings);
        CHECK(plain == 47 && hyst == 3, "THEORY.md: 47 and 3");
        CHECK(plain == count_transitions_by_sequence(dist, 6.0, 6.0) &&
                  hyst == count_transitions_by_sequence(dist, 5.5, 6.5),
              "second counting method agrees");
        CHECK(clean_crossings == 3, "sin(0.02 t) changes sign at t = 157, 314, 471");
    }
    {
        example("13.20", "Transitions against band width");
        std::vector<double> dist = hover_signal(6.0, 0.8, 0.15, 5);
        const double halves[] = { 0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7 };
        int prev = 1 << 30;
        bool mono = true;
        for (double hw : halves) {
            int t = count_transitions(dist, 6.0 - hw, 6.0 + hw);
            std::printf("band 6 -/+ %.2f (width %.1f sigma): %2d transitions\n", hw, 2 * hw / 0.15, t);
            CHECK(t == count_transitions_by_sequence(dist, 6.0 - hw, 6.0 + hw), "two methods agree");
            mono = mono && t <= prev;
            prev = t;
        }
        CHECK(mono, "wider bands never add transitions here");
        CHECK(prev == 3, "wide band: exactly the three real crossings");
    }
    {
        example("13.21", "A guard with two hysteresis bands");
        std::mt19937 rng(13);
        std::normal_distribution<double> noise(0.0, 0.15);
        std::vector<float> d;
        for (int t = 0; t <= 380; t++) d.push_back(static_cast<float>(10.0 - 0.025 * t + noise(rng)));
        for (int t = 0; t < 40; t++) d.push_back(static_cast<float>(0.5 + std::abs(noise(rng))));
        for (int t = 0; t <= 380; t++) d.push_back(static_cast<float>(0.5 + 0.025 * t + noise(rng)));
        GuardState plain = GuardState::Patrol;
        HysteresisGuard hg;
        GuardState hprev = GuardState::Patrol;
        int plain_n = 0, hyst_n = 0;
        std::string hlog;
        for (float x : d) {
            GuardState np = decide_plain(plain, x);
            plain_n += np != plain;
            plain = np;
            GuardState nh = hg.update(x);
            if (nh != hprev) {
                hyst_n++;
                hlog += std::string(" ") + guard_state_name(nh);
            }
            hprev = nh;
        }
        std::printf("%zu ticks: approach 10 m -> 0.5 m at 0.025 m/tick, hold, retreat; noise sigma 0.15 m\n", d.size());
        std::printf("single thresholds (6, 1.5):      %2d transitions\n", plain_n);
        std::printf("bands (6/7 and 1.5/2):           %2d transitions:%s\n", hyst_n, hlog.c_str());
        CHECK(hyst_n == 4 && hlog == " Chase Attack Chase Patrol", "the minimum: four transitions");
        CHECK(plain_n > 3 * hyst_n && plain_n == 24, "single thresholds chatter");
        CHECK(d.size() == 802, "381 + 40 + 381 ticks");
    }
    {
        example("13.22", "Following a path in world space");
        std::vector<GridPos> path = find_path_astar(demo, start, goal);
        auto centre = [](GridPos p) { return Vec2{ p.x + 0.5f, p.y + 0.5f }; };
        const float speed = 2.0f, dt = 1.0f / 60.0f;
        struct Walk { int ticks; float travelled, last_step; Vec2 end; };
        auto walk = [&](float arrive_eps) {
            Vec2 pos = centre(path[0]);
            std::size_t next = 1;
            Walk r{ 0, 0.0f, 0.0f, {} };
            while (next < path.size()) {
                float budget = speed * dt, moved = 0.0f;
                while (budget > 0.0f && next < path.size()) {
                    Vec2 to = centre(path[next]) - pos;
                    float len = to.length();
                    if (len <= budget + arrive_eps) {  /* reach the waypoint, carry the rest */
                        pos = centre(path[next]);
                        budget -= std::min(len, budget);
                        moved += len;
                        next++;
                    } else {
                        pos += to.normalized() * budget;
                        moved += budget;
                        budget = 0.0f;
                    }
                }
                r.travelled += moved;
                r.last_step = moved;
                r.ticks++;
            }
            r.end = pos;
            return r;
        };
        const Walk exact = walk(0.0f), tol = walk(1e-3f);
        std::printf("13 tiles at %.0f tiles/s, dt = 1/60 s: exact arithmetic needs 13 / (2/60) = %.0f ticks\n",
                    speed, 13.0 / (2.0 / 60.0));
        std::printf("arrive when len <= step:          %d ticks, last tick moved %.1e tiles\n", exact.ticks,
                    exact.last_step);
        std::printf("arrive when len <= step + 0.001:  %d ticks\n", tol.ticks);
        std::printf("both end at (%.2f, %.2f), the centre of G (8, 1)\n", tol.end.x, tol.end.y);
        CHECK(std::lround(13.0 / (2.0 / 60.0)) == 390, "390 ticks in exact arithmetic");
        CHECK(exact.ticks == 391 && exact.last_step < 1e-3f, "float drift costs a 391st, tiny tick");
        CHECK(tol.ticks == 390, "a tolerance absorbs the drift");
        CHECK(exact.end.x == 8.5f && exact.end.y == 1.5f && tol.end.x == 8.5f && tol.end.y == 1.5f,
              "snapped exactly to the last centre");
        CHECK_CLOSE(exact.travelled, 13.0, 1e-3, "path length 13");
    }
    {
        example("13.23", "Time-slicing a search across frames");
        const long budgets[] = { 250, 500, 1000, 5000 };
        for (long b : budgets) {
            SlicedAStar search(rgrid, RW, RH, 0, 0, RW - 1, RH - 1);
            int frames = 0;
            while (!search.step(b)) frames++;
            frames++;
            std::printf("budget %4ld expansions/frame: done in frame %2d, cost %d, expanded %ld\n", b,
                        frames, search.cost(), search.expanded());
            CHECK(search.cost() == rm.cost && search.expanded() == rm.expanded, "same result as one shot");
            CHECK(frames == (rm.expanded + b - 1) / b, "frames = ceil(expanded / budget)");
        }
    }

    /* ---- Exercise answers (not quoted in the chapter) ------------------ */
    std::printf("\n--- Exercise answers\n");
    {
        /* 13.1: edges of an open W x H grid */
        int W = 96, H = 96;
        Grid<int> open(W, H, 0);
        int deg = 0;
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++)
                for (int k = 0; k < 4; k++) deg += open.in_bounds(x + DX[k], y + DY[k]);
        std::printf("open 96x96 grid edges %d\n", deg / 2);
        CHECK(deg / 2 == H * (W - 1) + W * (H - 1) && deg / 2 == 18240, "Exercise 13.1");
        /* 13.2: index arithmetic */
        CHECK(95 * 96 + 95 == 9215 && 4321 % 96 == 1 && 4321 / 96 == 45, "Exercise 13.2");
    }
    {
        /* 13.4: BFS from the centre of an open 5x5 grid */
        Grid<int> g5(5, 5, 0);
        BfsResult b = bfs(g5, GridPos{ 2, 2 });
        int far = 0, at2 = 0;
        for (int d : b.dist) { far = std::max(far, d); at2 += (d == 2); }
        std::printf("5x5 from centre: farthest %d, %d tiles at distance 2\n", far, at2);
        CHECK(far == 4 && at2 == 8, "Exercise 13.4");
        /* 13.5: marking visited on pop instead of push */
        Grid<int> g10(10, 10, 0);
        BfsResult on_push = bfs(g10, GridPos{ 0, 0 }, true);
        BfsResult on_pop = bfs(g10, GridPos{ 0, 0 }, false);
        std::printf("10x10 from corner: pushes %ld (mark on push) vs %ld (mark on pop)\n", on_push.pushes,
                    on_pop.pushes);
        CHECK(on_push.pushes == 100 && on_pop.pushes == 181, "Exercise 13.5 pushes");
        CHECK(on_push.dist == on_pop.dist, "Exercise 13.5 distances still right");
    }
    {
        /* 13.7: a negative edge breaks Dijkstra: A->B 2, A->C 3, C->B -2 */
        int dij_b = 2;                        /* B is popped at 2 before C (3) and never revisited */
        int true_b = std::min(2, 3 - 2);
        std::printf("negative edge: Dijkstra B = %d, true B = %d\n", dij_b, true_b);
        CHECK(true_b == 1 && dij_b != true_b, "Exercise 13.7");
    }
    {
        /* 13.9: the hand graph with C-B = 3 */
        auto run5 = [](const int (&W)[5][5], int& pushes, int& stale) {
            std::vector<int> dist(5, 1 << 29);
            dist[0] = 0;
            using E = std::pair<int, int>;
            std::priority_queue<E, std::vector<E>, std::greater<E>> open;
            open.emplace(0, 0);
            pushes = 1;
            stale = 0;
            while (!open.empty()) {
                auto [d, u] = open.top();
                open.pop();
                if (d > dist[static_cast<std::size_t>(u)]) { stale++; continue; }
                for (int v = 0; v < 5; v++)
                    if (W[u][v] && d + W[u][v] < dist[static_cast<std::size_t>(v)]) {
                        dist[static_cast<std::size_t>(v)] = d + W[u][v];
                        open.emplace(dist[static_cast<std::size_t>(v)], v);
                        pushes++;
                    }
            }
            return dist;
        };
        const int W3[5][5] = {
            { 0, 4, 1, 0, 0 }, { 4, 0, 3, 1, 0 }, { 1, 3, 0, 5, 0 }, { 0, 1, 5, 0, 3 }, { 0, 0, 0, 3, 0 },
        };
        int pushes = 0, stale = 0;
        std::vector<int> d3 = run5(W3, pushes, stale);
        std::printf("C-B = 3: B %d, D %d, E %d; %d pushes, %d stale\n", d3[1], d3[3], d3[4], pushes, stale);
        CHECK(d3[1] == 4 && d3[3] == 5 && d3[4] == 8 && pushes == 6 && stale == 1, "Exercise 13.9");
    }
    {
        /* 13.10: the course search with a max-heap: still a path, not shortest */
        const int w = demo.width(), h = demo.height();
        std::vector<int> g(static_cast<std::size_t>(w * h), 1 << 29), came(static_cast<std::size_t>(w * h), -1);
        using OE = std::tuple<int, int, int>;
        std::priority_queue<OE> open;                 /* the bug: no std::greater */
        auto hm = [&](int x, int y) { return std::abs(x - goal.x) + std::abs(y - goal.y); };
        g[static_cast<std::size_t>(start.y * w + start.x)] = 0;
        open.emplace(hm(start.x, start.y), start.x, start.y);
        while (!open.empty()) {
            auto [f, x, y] = open.top();
            open.pop();
            if (x == goal.x && y == goal.y) break;
            if (f - hm(x, y) > g[static_cast<std::size_t>(y * w + x)]) continue;
            for (int k = 0; k < 4; k++) {
                int nx = x + DX[k], ny = y + DY[k];
                if (!demo.in_bounds(nx, ny) || demo.at(nx, ny) != 0) continue;
                int ng = g[static_cast<std::size_t>(y * w + x)] + 1;
                if (ng < g[static_cast<std::size_t>(ny * w + nx)]) {
                    g[static_cast<std::size_t>(ny * w + nx)] = ng;
                    came[static_cast<std::size_t>(ny * w + nx)] = y * w + x;
                    open.emplace(ng + hm(nx, ny), nx, ny);
                }
            }
        }
        int steps = 0;
        for (int cur = goal.y * w + goal.x; came[static_cast<std::size_t>(cur)] != -1;
             cur = came[static_cast<std::size_t>(cur)])
            steps++;
        std::printf("max-heap bug on the demo map: path of %d steps (shortest is 13)\n", steps);
        CHECK(steps == 17, "Exercise 13.10: the max-heap path is longer");
        CHECK(steps == g[18], "path steps equal the recorded g at G");
        /* 13.12: pushes bounded by 1 + directed edges on the demo map */
        std::vector<int> grid01(static_cast<std::size_t>(w * h));
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) grid01[static_cast<std::size_t>(y * w + x)] = demo.at(x, y);
        SearchStats s = astar_stats(grid01, w, h, start.x, start.y, goal.x, goal.y, h_zero);
        std::printf("demo map Dijkstra pushes %ld <= 185\n", s.pushes);
        CHECK(s.pushes <= 1 + 184 && s.pushes == 54, "Exercise 13.12");
    }
    {
        /* 13.14: Euclidean is consistent but weaker than Manhattan */
        SearchStats e = astar_stats(rgrid, RW, RH, 0, 0, RW - 1, RH - 1, h_euclid);
        std::printf("Euclidean A*: cost %d, expanded %ld\n", e.cost, e.expanded);
        CHECK(e.cost == 190 && e.expanded == 6155 && e.expanded > rm.expanded && e.expanded < rd.expanded, "Exercise 13.14");
        /* 13.15: octile on an 8-connected grid with sqrt(2) diagonals */
        long bad = 0;
        const double r2 = std::sqrt(2.0);
        for (int y = 0; y < 40; y++)
            for (int x = 0; x < 40; x++)
                for (int ddx = -1; ddx <= 1; ddx++)
                    for (int ddy = -1; ddy <= 1; ddy++) {
                        if (!ddx && !ddy) continue;
                        double c = (ddx && ddy) ? r2 : 1.0;
                        if (h_octile(x, y, 17, 23) > c + h_octile(x + ddx, y + ddy, 17, 23) + 1e-12) bad++;
                    }
        std::printf("octile on 8-connected grid: %ld inconsistent moves\n", bad);
        CHECK(bad == 0, "Exercise 13.15");
    }
    {
        /* 13.17: high-g ties on an empty grid expand exactly one path */
        std::vector<int> empty(static_cast<std::size_t>(20 * 10), 0);
        SearchStats s = astar_stats(empty, 20, 10, 0, 0, 19, 9, h_manhattan, Tie::HighG);
        std::printf("20x10 empty, high-g ties: expanded %ld = 20 + 10 - 1\n", s.expanded);
        CHECK(s.expanded == 29, "Exercise 13.17");
        /* 13.18: corners cut off; fraction of seeds with a corner-to-corner path */
        int ok = 0, isolated = 0;
        const int trials = 400;
        for (int seed = 1; seed <= trials; seed++) {
            std::vector<int> g = make_random_grid(RW, RH, static_cast<unsigned>(seed), 0.25);
            SearchStats st = astar_stats(g, RW, RH, 0, 0, RW - 1, RH - 1, h_manhattan);
            ok += st.cost >= 0;
            bool c0 = g[1] && g[static_cast<std::size_t>(RW)];
            bool c1 = g[g.size() - 2] && g[g.size() - 1 - static_cast<std::size_t>(RW)];
            isolated += (c0 || c1);
        }
        std::printf("random 96x96 maps: %d of %d have a path; %d have an isolated corner\n", ok, trials,
                    isolated);
        const double p_fail = 1.0 - (15.0 / 16.0) * (15.0 / 16.0);
        std::printf("P(some corner isolated) = 1 - (15/16)^2 = %.4f\n", p_fail);
        CHECK(trials - ok >= isolated, "every isolated corner is a failure");
        CHECK(ok == 277 && isolated == 35, "Exercise 13.18 counts");
        CHECK_CLOSE(double(isolated) / trials, p_fail, 0.3, "isolation rate near 1/8");
    }
    {
        /* 13.19: an enum class can hold a value that is no enumerator */
        GuardState odd = static_cast<GuardState>(3);
        std::printf("guard_state_name(GuardState(3)) = %s\n", guard_state_name(odd));
        CHECK(std::string(guard_state_name(odd)) == "unknown", "Exercise 13.19");
        /* 13.21: constant signal at the threshold */
        std::vector<double> flat = hover_signal(6.0, 0.0, 0.15, 5);
        int p = count_transitions(flat, 6.0, 6.0), q = count_transitions(flat, 5.5, 6.5);
        std::printf("flat 6 m + noise: %d transitions plain, %d with the band\n", p, q);
        CHECK(p == 311 && q == 0, "Exercise 13.21");
    }
    {
        /* Exercises 13.23 and 13.24 */
        const int ticks3 = static_cast<int>(std::lround(13.0 / (3.0 / 60.0)));
        std::printf("13 tiles at 3 tiles/s: %d ticks; budget 1000 -> %ld frames\n", ticks3,
                    (rm.expanded + 999) / 1000);
        CHECK(ticks3 == 260 && (rm.expanded + 999) / 1000 == 3, "Exercises 13.23, 13.24");
    }

    return book_finish(13);
}
