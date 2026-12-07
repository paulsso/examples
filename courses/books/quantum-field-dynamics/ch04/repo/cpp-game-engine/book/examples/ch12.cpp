/* ============================================================================
 * ch12.cpp - worked examples for Chapter 12 of the book: The Renderer
 * Abstraction.
 *
 * Every ```text block in book/12-renderer.md is printed by this program, and
 * every number the chapter states is checked here with CHECK/CHECK_CLOSE.
 * The course's own code (IRenderer, ConsoleRenderer, Animation, draw_scene,
 * Grid<T>) is reused by including main.cpp with its main() renamed.
 *
 * Built by `make book-check CH=12` with -std=c++20 -Wall -Wextra -pedantic
 * -O1 plus AddressSanitizer and UBSan. No undefined behaviour is executed,
 * no addresses or timings are printed, and nothing depends on scheduling.
 * Platform assumed by the text: x86-64 Linux, GCC 13, libstdc++, Itanium ABI.
 * ========================================================================== */

#define main course_main
#include "../../main.cpp"
#undef main

#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <type_traits>
#include <utility>

#include "book_check.h"

namespace book12 {

/* ---- capturing what present() writes to std::cout ------------------------ */

/* RAII guard: while it lives, std::cout writes into a string. */
class CoutCapture {
public:
    CoutCapture() : old_(std::cout.rdbuf(buffer_.rdbuf())) {}
    ~CoutCapture() { std::cout.rdbuf(old_); }
    CoutCapture(const CoutCapture&) = delete;
    CoutCapture& operator=(const CoutCapture&) = delete;
    std::string str() const { return buffer_.str(); }

private:
    std::ostringstream buffer_;
    std::streambuf* old_;
};

template <typename F>
std::string capture(F&& f)
{
    CoutCapture cap;
    f();
    return cap.str();
}

/* Character at row y (0 = first framebuffer row), column x of a presented
 * frame: skip the top border line, then "| " before the cells. */
char frame_at(const std::string& frame, int x, int y)
{
    std::istringstream in(frame);
    std::string line;
    std::getline(in, line); /* top border */
    for (int r = 0; r <= y; ++r) std::getline(in, line);
    return line.at(static_cast<std::size_t>(x) + 2);
}

/* ---- 12.2 decorators and test doubles ------------------------------------ */

class CountingRenderer final : public IRenderer {
public:
    explicit CountingRenderer(IRenderer& inner) : inner_(inner) {}
    void clear(char bg) override { ++clears; inner_.clear(bg); }
    void draw_glyph(int x, int y, char g) override { ++glyphs; inner_.draw_glyph(x, y, g); }
    void draw_text(int x, int y, const std::string& t) override { ++texts; inner_.draw_text(x, y, t); }
    void present() override { ++presents; inner_.present(); }
    int width() const override { ++widths; return inner_.width(); }
    int height() const override { ++heights; return inner_.height(); }

    long total() const { return clears + glyphs + texts + presents + widths + heights; }

    long clears = 0, glyphs = 0, texts = 0, presents = 0;
    mutable long widths = 0, heights = 0;

private:
    IRenderer& inner_;
};

/* Camera decorator: shifts every coordinate by (-cam_x, -cam_y). */
class CameraRenderer final : public IRenderer {
public:
    CameraRenderer(IRenderer& inner, int cam_x, int cam_y) : inner_(inner), cx_(cam_x), cy_(cam_y) {}
    void clear(char bg) override { inner_.clear(bg); }
    void draw_glyph(int x, int y, char g) override { inner_.draw_glyph(x - cx_, y - cy_, g); }
    void draw_text(int x, int y, const std::string& t) override { inner_.draw_text(x - cx_, y - cy_, t); }
    void present() override { inner_.present(); }
    int width() const override { return inner_.width(); }
    int height() const override { return inner_.height(); }

private:
    IRenderer& inner_;
    int cx_, cy_;
};

/* Records every call as a line of text: a test double. */
class RecordingRenderer final : public IRenderer {
public:
    RecordingRenderer(int w, int h) : w_(w), h_(h) {}
    void clear(char bg) override { log.push_back(std::string("clear '") + bg + "'"); }
    void draw_glyph(int x, int y, char g) override
    {
        log.push_back("glyph " + std::to_string(x) + " " + std::to_string(y) + " '" + g + "'");
    }
    void draw_text(int x, int y, const std::string& t) override
    {
        log.push_back("text " + std::to_string(x) + " " + std::to_string(y) + " \"" + t + "\"");
    }
    void present() override { log.push_back("present"); }
    int width() const override { return w_; }
    int height() const override { return h_; }
    std::vector<std::string> log;

private:
    int w_, h_;
};

/* Does nothing: the headless-server backend. */
class NullRenderer final : public IRenderer {
public:
    NullRenderer(int w, int h) : w_(w), h_(h) {}
    void clear(char) override {}
    void draw_glyph(int, int, char) override {}
    void draw_text(int, int, const std::string&) override {}
    void present() override {}
    int width() const override { return w_; }
    int height() const override { return h_; }

private:
    int w_, h_;
};

/* ---- 12.3 double buffering ----------------------------------------------- */

class DoubleBufferedRenderer final : public IRenderer {
public:
    DoubleBufferedRenderer(int w, int h) : front_(w, h, ' '), back_(w, h, ' ') {}
    void clear(char bg) override
    {
        for (int y = 0; y < back_.height(); ++y)
            for (int x = 0; x < back_.width(); ++x) back_.at(x, y) = bg;
    }
    void draw_glyph(int x, int y, char g) override
    {
        if (back_.in_bounds(x, y)) back_.at(x, y) = g;
    }
    void draw_text(int x, int y, const std::string& t) override
    {
        for (std::size_t i = 0; i < t.size(); ++i) draw_glyph(x + static_cast<int>(i), y, t[i]);
    }
    void present() override
    {
        using std::swap;
        swap(front_, back_); /* O(1): exchanges the two vectors' buffers */
        ++frames_presented;
    }
    int width() const override { return back_.width(); }
    int height() const override { return back_.height(); }

    const Grid<char>& front() const { return front_; }
    const Grid<char>& back() const { return back_; }
    long frames_presented = 0;

private:
    Grid<char> front_;
    Grid<char> back_;
};

std::string grid_row(const Grid<char>& g, int y)
{
    std::string s;
    for (int x = 0; x < g.width(); ++x) s += g.at(x, y);
    return s;
}

/* ---- 12.4 rasterization -------------------------------------------------- */

using Pixels = std::vector<std::pair<int, int>>;

/* All-octant Bresenham (the course's THEORY.md version). */
Pixels line(int x0, int y0, int x1, int y1)
{
    Pixels px;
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

/* Midpoint algorithm for the first octant 0 <= dy <= dx, from F(x,y). */
Pixels line_midpoint(int x0, int y0, int x1, int y1, std::vector<int>* trace = nullptr, bool ne_on_tie = false)
{
    Pixels px;
    const int dx = x1 - x0, dy = y1 - y0;
    int d = 2 * dy - dx;
    int y = y0;
    for (int x = x0; x <= x1; ++x) {
        px.push_back({ x, y });
        if (trace) trace->push_back(d);
        if (d > 0 || (ne_on_tie && d == 0)) { ++y; d += 2 * (dy - dx); } /* NE */
        else       { d += 2 * dy; }             /* E  */
    }
    return px;
}

/* The obvious method: step x, round y. Only correct for |slope| <= 1. */
Pixels line_round_x(int x0, int y0, int x1, int y1)
{
    Pixels px;
    const int step = x0 <= x1 ? 1 : -1;
    for (int x = x0;; x += step) {
        double t = x1 == x0 ? 0.0 : double(x - x0) / (x1 - x0);
        px.push_back({ x, static_cast<int>(std::floor(y0 + t * (y1 - y0) + 0.5)) });
        if (x == x1) break;
    }
    return px;
}

/* Canonical endpoints: always rasterize from the lexicographically smaller
 * endpoint, then reverse if needed so the order still runs a -> b. */
Pixels line_canonical(int x0, int y0, int x1, int y1)
{
    if (std::pair(x0, y0) <= std::pair(x1, y1)) return line(x0, y0, x1, y1);
    Pixels px = line(x1, y1, x0, y0);
    std::reverse(px.begin(), px.end());
    return px;
}

void draw_line(IRenderer& r, int x0, int y0, int x1, int y1, char c)
{
    for (auto [x, y] : line(x0, y0, x1, y1)) r.draw_glyph(x, y, c);
}

bool eight_connected(const Pixels& px)
{
    for (std::size_t i = 1; i < px.size(); ++i)
        if (std::abs(px[i].first - px[i - 1].first) > 1 || std::abs(px[i].second - px[i - 1].second) > 1 ||
            px[i] == px[i - 1])
            return false;
    return true;
}

/* Largest minor-axis distance from the ideal line through (0,0)-(x1,y1). */
double max_deviation(const Pixels& px, int x0, int y0, int x1, int y1)
{
    const int dx = x1 - x0, dy = y1 - y0;
    double worst = 0.0;
    for (auto [x, y] : px) {
        double dev = 0.0;
        if (std::abs(dx) >= std::abs(dy)) {
            if (dx != 0) dev = std::fabs((y - y0) - double(dy) * (x - x0) / dx);
        } else {
            dev = std::fabs((x - x0) - double(dx) * (y - y0) / dy);
        }
        worst = std::max(worst, dev);
    }
    return worst;
}

struct LineStats {
    long lines = 0, bad_count = 0, gaps = 0, bad_dev = 0, asym = 0;
};

template <typename L>
LineStats exhaustive(L rasterize)
{
    LineStats s;
    for (int x1 = -12; x1 <= 12; ++x1)
        for (int y1 = -12; y1 <= 12; ++y1) {
            Pixels px = rasterize(0, 0, x1, y1);
            ++s.lines;
            const int n = std::max(std::abs(x1), std::abs(y1));
            if (static_cast<int>(px.size()) != n + 1) ++s.bad_count;
            if (!eight_connected(px)) ++s.gaps;
            if (max_deviation(px, 0, 0, x1, y1) > 0.5 + 1e-12) ++s.bad_dev;
            Pixels back = rasterize(x1, y1, 0, 0);
            std::reverse(back.begin(), back.end());
            s.asym += (back != px);
        }
    return s;
}

/* Edge function for triangle rasterization: > 0 means p is left of a->b in
 * a y-down raster (counterclockwise winding on screen means clockwise math). */
long edge(long ax, long ay, long bx, long by, long px, long py)
{
    return (bx - ax) * (py - ay) - (by - ay) * (px - ax);
}

/* Rasterize triangle (doubled coordinates so pixel centres are integers).
 * rule: 0 = inclusive (>= 0), 1 = exclusive (> 0), 2 = top-left. */
void raster_triangle(Grid<int>& hits, std::array<std::pair<long, long>, 3> v, int rule)
{
    /* Orient so that inside means all edge functions >= 0 in y-down coords. */
    if (edge(v[0].first, v[0].second, v[1].first, v[1].second, v[2].first, v[2].second) < 0)
        std::swap(v[1], v[2]);
    for (int y = 0; y < hits.height(); ++y)
        for (int x = 0; x < hits.width(); ++x) {
            const long px = 2 * x + 1, py = 2 * y + 1; /* centre (x+0.5, y+0.5), doubled */
            bool inside = true;
            for (int i = 0; i < 3; ++i) {
                auto [ax, ay] = v[static_cast<std::size_t>(i)];
                auto [bx, by] = v[static_cast<std::size_t>((i + 1) % 3)];
                const long e = edge(ax, ay, bx, by, px, py);
                bool ok;
                if (rule == 0) ok = e >= 0;
                else if (rule == 1) ok = e > 0;
                else {
                    /* With this winding (interior on the positive side of
                     * every edge, y down), a top edge is horizontal and
                     * runs left to right, and a left edge runs upward. */
                    const bool top = (by == ay) && (bx > ax);
                    const bool left = by < ay;
                    ok = e > 0 || (e == 0 && (top || left));
                }
                if (!ok) { inside = false; break; }
            }
            if (inside) ++hits.at(x, y);
        }
}

} // namespace book12

using namespace book12;

int main()
{
    /* ===================================================================== */
    /* 12.1 */
    example("12.1", "draw_scene through an IRenderer&");
    {
        std::string out = capture([] { demo_renderer(); });
        std::cout << out;
        /* hero at x = 8, 11, 14 on row 3; glyphs | / - ; tree at x = 3 */
        std::size_t f1 = out.find("frame 1:"), f2 = out.find("frame 2:"), f3 = out.find("frame 3:");
        std::string fr1 = out.substr(f1 + 9, f2 - f1 - 9);
        std::string fr2 = out.substr(f2 + 9, f3 - f2 - 9);
        std::string fr3 = out.substr(f3 + 9);
        CHECK(frame_at(fr1, 8, 3) == '|' && frame_at(fr2, 11, 3) == '/' && frame_at(fr3, 14, 3) == '-',
              "hero glyphs and positions");
        CHECK(frame_at(fr1, 3, 3) == 'T' && frame_at(fr1, 0, 4) == '=' && frame_at(fr1, 19, 4) == '=',
              "tree and ground");
        CHECK(fr1.substr(0, 24) == "+----------------------+", "border is width+4 = 24 chars");
    }

    example("12.2", "An abstract class with a virtual destructor");
    {
        std::printf("is_abstract<IRenderer>             %d\n", int(std::is_abstract_v<IRenderer>));
        std::printf("has_virtual_destructor<IRenderer>  %d\n", int(std::has_virtual_destructor_v<IRenderer>));
        std::printf("is_final<ConsoleRenderer>          %d\n", int(std::is_final_v<ConsoleRenderer>));
        std::printf("sizeof(IRenderer)        %zu  (one vptr)\n", sizeof(IRenderer));
        std::printf("sizeof(Grid<char>)       %zu  (int, int, std::vector<char>)\n", sizeof(Grid<char>));
        std::printf("sizeof(ConsoleRenderer)  %zu  (vptr + Grid<char>)\n", sizeof(ConsoleRenderer));
        std::unique_ptr<IRenderer> r = std::make_unique<ConsoleRenderer>(20, 5);
        std::printf("unique_ptr<IRenderer> owns a %dx%d ConsoleRenderer\n", r->width(), r->height());
        r.reset(); /* ~ConsoleRenderer runs through the virtual destructor */
        CHECK(std::is_abstract_v<IRenderer> && std::has_virtual_destructor_v<IRenderer>, "abstract + virtual dtor");
        CHECK(std::is_final_v<ConsoleRenderer> && std::is_polymorphic_v<ConsoleRenderer>, "final");
        CHECK(sizeof(IRenderer) == sizeof(void*), "IRenderer is one pointer");
        CHECK(sizeof(Grid<char>) == 2 * sizeof(int) + sizeof(std::vector<char>) && sizeof(Grid<char>) == 32,
              "Grid<char> = 32");
        CHECK(sizeof(ConsoleRenderer) == sizeof(void*) + sizeof(Grid<char>) && sizeof(ConsoleRenderer) == 40,
              "ConsoleRenderer = 40");
        CHECK(sizeof(std::vector<char>) == 3 * sizeof(void*), "vector is three pointers");
        CHECK(!std::is_constructible_v<IRenderer>, "cannot create an IRenderer");
    }

    example("12.3", "Clipping is part of the contract");
    {
        ConsoleRenderer c(10, 3);
        IRenderer& r = c;
        r.clear('.');
        r.draw_glyph(-1, 0, 'X');
        r.draw_glyph(10, 0, 'X');
        r.draw_glyph(0, -1, 'X');
        r.draw_glyph(0, 3, 'X');
        r.draw_glyph(0, 0, '@');
        r.draw_text(6, 1, "score: 120");
        r.draw_text(-3, 2, "hello");
        std::string out = capture([&] { r.present(); });
        std::cout << out;
        CHECK(frame_at(out, 0, 0) == '@' && frame_at(out, 1, 0) == '.', "only the in-bounds X-free glyph");
        CHECK(frame_at(out, 6, 1) == 's' && frame_at(out, 9, 1) == 'r', "text clipped at the right edge");
        CHECK(frame_at(out, 0, 2) == 'l' && frame_at(out, 1, 2) == 'o' && frame_at(out, 2, 2) == '.',
              "text clipped at the left edge");
        CHECK(out.find('X') == std::string::npos, "no X visible");
    }

    /* ===================================================================== */
    /* 12.1.2 */
    example("12.4", "The vtable slots behind IRenderer");
    {
        /* Itanium ABI: a pointer to a virtual member function stores
         * 1 + (byte offset of its slot in the vtable) in its first word. */
        struct Ptmf { std::ptrdiff_t ptr, adj; };
        auto slot = [](auto pm) {
            static_assert(sizeof(pm) == sizeof(Ptmf));
            Ptmf p;
            std::memcpy(&p, &pm, sizeof p);
            return p.ptr - 1;
        };
        const std::ptrdiff_t s[] = { slot(&IRenderer::clear), slot(&IRenderer::draw_glyph),
                                     slot(&IRenderer::draw_text), slot(&IRenderer::present),
                                     slot(&IRenderer::width), slot(&IRenderer::height) };
        const char* names[] = { "clear", "draw_glyph", "draw_text", "present", "width", "height" };
        std::printf("sizeof(void (IRenderer::*)()) = %zu\n", sizeof(&IRenderer::present));
        for (int i = 0; i < 6; ++i)
            std::printf("%-10s vtable byte offset %2td  (slot %td)\n", names[i], s[i], s[i] / 8);
        CHECK(sizeof(&IRenderer::present) == 16, "ptmf is two words");
        bool ok = true;
        for (int i = 0; i < 6; ++i) ok = ok && s[i] == 16 + 8 * i;
        CHECK(ok, "slots follow the two destructor slots in declaration order");
    }

    example("12.5", "Fine versus coarse draw calls");
    {
        NullRenderer nr(80, 25);
        CountingRenderer per_glyph(nr), per_text(nr), per_cell(nr);
        const std::string msg = "GAME OVER, 1UP!";
        for (std::size_t i = 0; i < msg.size(); ++i) per_glyph.draw_glyph(30 + int(i), 12, msg[i]);
        per_text.draw_text(30, 12, msg);
        for (int y = 0; y < 25; ++y)
            for (int x = 0; x < 80; ++x) per_cell.draw_glyph(x, y, ' ');
        const long per_second = per_cell.glyphs * 60;
        std::printf("%zu-character message: %ld draw_glyph calls, or %ld draw_text call\n", msg.size(),
                    per_glyph.glyphs, per_text.texts);
        std::printf("80x25 screen cell by cell: %ld calls per frame, %ld per second at 60 Hz\n",
                    per_cell.glyphs, per_second);
        CHECK(per_glyph.glyphs == 15 && per_text.texts == 1 && per_text.glyphs == 0, "15 vs 1");
        CHECK(per_cell.glyphs == 2000 && per_second == 120000, "2000 and 120000");
    }

    /* ===================================================================== */
    /* 12.2 */
    example("12.6", "A counting decorator around draw_scene");
    {
        ConsoleRenderer console(20, 5);
        CountingRenderer counting(console);
        std::string frame = capture([&] { draw_scene(counting, 8, '|'); });
        std::printf("clear %ld  draw_glyph %ld  draw_text %ld  present %ld  width %ld  height %ld\n",
                    counting.clears, counting.glyphs, counting.texts, counting.presents, counting.widths,
                    counting.heights);
        std::printf("virtual calls through the interface: %ld\n", counting.total());
        CHECK(counting.clears == 1 && counting.glyphs == 22 && counting.texts == 1 && counting.presents == 1,
              "draw counts");
        CHECK(counting.widths == 21 && counting.heights == 22, "width tested 21 times, height 22");
        CHECK(counting.total() == 68, "68 calls");
        CHECK(frame_at(frame, 8, 3) == '|', "frame still drawn");
    }

    example("12.7", "What the game asked for versus what the backend drew");
    {
        ConsoleRenderer fb(16, 6);
        CountingRenderer counting(fb);
        IRenderer& r = counting;
        r.clear('.');
        draw_line(r, 0, 0, 15, 5, '*');
        draw_line(r, 0, 5, 15, 5, '=');
        draw_line(r, 20, 0, 30, 3, '#'); /* entirely off-screen */
        std::string out = capture([&] { r.present(); });
        std::cout << out;
        long visible = 0;
        for (auto [x, y] : line(0, 0, 15, 5)) visible += (x < 16 && y < 6);
        for (auto [x, y] : line(0, 5, 15, 5)) visible += (x < 16 && y < 6);
        long clipped = 0;
        for (auto [x, y] : line(20, 0, 30, 3)) clipped += !(x >= 0 && x < 16 && y >= 0 && y < 6);
        long stars = 0, equals = 0;
        for (char ch : out) { stars += ch == '*'; equals += ch == '='; }
        std::printf("draw_glyph calls seen by the decorator: %ld (visible %ld, clipped %ld)\n",
                    counting.glyphs, visible, clipped);
        std::printf("cells showing '*': %ld, cells showing '=': %ld\n", stars, equals);
        CHECK(counting.glyphs == 43 && counting.glyphs == 16 + 16 + 11, "43 calls");
        CHECK(visible == 32 && clipped == 11, "32 visible, 11 clipped");
        CHECK(stars == 14 && equals == 16, "the '=' row overwrote two '*'");
    }

    example("12.8", "Stacking decorators: a camera inside a counter");
    {
        ConsoleRenderer console(20, 5);
        CameraRenderer camera(console, 6, 0); /* the camera has scrolled 6 cells right */
        CountingRenderer counting(camera);
        std::string out = capture([&] { draw_scene(counting, 8, '|'); });
        std::cout << out;
        std::printf("calls counted: %ld (the camera changes where, not how many)\n", counting.total());
        CHECK(frame_at(out, 2, 3) == '|', "hero at 8 - 6 = 2");
        CHECK(out.find('T') == std::string::npos, "tree at 3 - 6 = -3 is clipped");
        CHECK(frame_at(out, 0, 0) == ' ' && frame_at(out, 1, 0) == '1', "\"score: 120\" shifted left by 6");
        CHECK(frame_at(out, 13, 4) == '=' && frame_at(out, 14, 4) == ' ', "ground ends at 19 - 6 = 13");
        CHECK(counting.total() == 68, "same 68 calls");
    }

    example("12.9", "A recording renderer");
    {
        RecordingRenderer rec(20, 5);
        draw_scene(rec, 8, '|');
        std::printf("%zu calls recorded; the first three and the last four:\n", rec.log.size());
        for (std::size_t i = 0; i < 3; ++i) std::printf("  %s\n", rec.log[i].c_str());
        std::printf("  ...\n");
        for (std::size_t i = rec.log.size() - 4; i < rec.log.size(); ++i) std::printf("  %s\n", rec.log[i].c_str());
        CHECK(rec.log.size() == 25, "1 clear + 22 glyphs + 1 text + 1 present");
        CHECK(rec.log[1] == "glyph 0 4 '='" && rec.log[22] == "glyph 8 3 '|'" && rec.log[24] == "present",
              "recorded order");
    }

    example("12.10", "A golden-frame test");
    {
        auto render = [](int hero_x, char glyph) {
            ConsoleRenderer c(20, 5);
            return capture([&] { draw_scene(c, hero_x, glyph); });
        };
        const std::string golden = render(8, '|'); /* checked in once, reviewed by a person */
        const std::string same = render(8, '|');
        const std::string changed = render(8, '/');
        auto first_diff = [](const std::string& a, const std::string& b) {
            std::istringstream ia(a), ib(b);
            std::string la, lb;
            int row = -1;
            while (std::getline(ia, la) && std::getline(ib, lb)) {
                if (la != lb)
                    for (std::size_t i = 0; i < la.size(); ++i)
                        if (la[i] != lb[i])
                            return "row " + std::to_string(row) + " column " + std::to_string(int(i) - 2) +
                                   ": expected '" + la[i] + "', got '" + lb[i] + "'";
                ++row;
            }
            return std::string("identical");
        };
        std::printf("golden vs same input:    %s\n", first_diff(golden, same).c_str());
        std::printf("golden vs changed glyph: %s\n", first_diff(golden, changed).c_str());
        std::printf("golden frame: %zu bytes\n", golden.size());
        CHECK(golden == same, "deterministic");
        CHECK(first_diff(golden, changed) == "row 3 column 8: expected '|', got '/'", "diff located");
        CHECK(golden.size() == 7 * 25, "7 lines of 24 chars + newline");
    }

    example("12.11", "A null renderer for a headless server");
    {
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
        NullRenderer null_r(20, 5);
        ConsoleRenderer console(20, 5);
        auto a = simulate(null_r, 1003);
        std::pair<int, std::size_t> b;
        std::string out = capture([&] { b = simulate(console, 1003); });
        std::printf("after 1003 frames: headless hero_x %d, glyph index %zu, bytes printed 0\n", a.first,
                    a.second);
        std::printf("after 1003 frames: console  hero_x %d, glyph index %zu, bytes printed %zu\n", b.first,
                    b.second, out.size());
        CHECK(a == b && a.first == 1003 % 20 && a.second == 1003 % 4, "same state");
        CHECK(out.size() == 1003u * 175u, "1003 frames of 175 bytes");
    }

    /* ===================================================================== */
    /* 12.3 */
    example("12.12", "The framebuffer is a row-major Grid<char>");
    {
        Grid<char> fb(20, 5, ' ');
        const std::ptrdiff_t off = &fb.at(3, 3) - &fb.at(0, 0);
        const std::ptrdiff_t last = &fb.at(19, 4) - &fb.at(0, 0);
        const std::ptrdiff_t down = &fb.at(3, 4) - &fb.at(3, 3);
        std::printf("cells: %d, bytes of glyph storage: %d\n", fb.width() * fb.height(), fb.width() * fb.height());
        std::printf("(3,3) is element %td = 3*20 + 3; (19,4) is element %td\n", off, last);
        std::printf("one row down is %td elements away; one column right is 1\n", down);
        CHECK(off == 63 && last == 99 && down == 20, "row-major offsets");
    }

    example("12.13", "Forgetting to clear leaves trails");
    {
        ConsoleRenderer c(20, 3);
        IRenderer& r = c;
        r.clear('.');
        std::string out;
        for (int f = 0; f < 3; ++f) {
            /* no clear here: the bug */
            r.draw_glyph(8 + 3 * f, 1, '@');
        }
        out = capture([&] { r.present(); });
        std::cout << "without clear():\n" << out;
        r.clear('.');
        r.draw_glyph(14, 1, '@');
        std::string out2 = capture([&] { r.present(); });
        std::cout << "with clear() before the last frame:\n" << out2;
        CHECK(std::count(out.begin(), out.end(), '@') == 3 && std::count(out2.begin(), out2.end(), '@') == 1,
              "3 vs 1");
    }

    example("12.14", "A torn frame");
    {
        /* Frame A has a pillar at x = 5, frame B at x = 8. The display scans
         * rows 0..4 of the single buffer while the renderer is rewriting it;
         * the renderer has finished rows 0..1 of B when scanout passes. */
        auto pillar = [](Grid<char>& g, int x) {
            for (int y = 0; y < g.height(); ++y)
                for (int i = 0; i < g.width(); ++i) g.at(i, y) = (i == x ? '#' : '.');
        };
        Grid<char> a(12, 5, '.'), b(12, 5, '.'), shared(12, 5, '.');
        pillar(a, 5);
        pillar(b, 8);
        pillar(shared, 5); /* the display shows A */
        std::vector<std::string> seen;
        for (int y = 0; y < 5; ++y) {
            if (y < 2)
                for (int x = 0; x < 12; ++x) shared.at(x, y) = b.at(x, y); /* renderer is ahead */
            seen.push_back(grid_row(shared, y));                         /* scanout reads row y */
            for (int x = 0; x < 12; ++x) shared.at(x, y) = b.at(x, y);   /* renderer catches up */
        }
        for (const auto& s : seen) std::printf("  %s\n", s.c_str());
        CHECK(seen[0][8] == '#' && seen[1][8] == '#' && seen[2][5] == '#' && seen[4][5] == '#',
              "top two rows from B, bottom three from A");
    }

    example("12.15", "Double buffering: draw to the back, swap on present");
    {
        DoubleBufferedRenderer db(12, 5);
        IRenderer& r = db;
        const char* back_storage = &db.back().at(0, 0);
        const char* front_storage = &db.front().at(0, 0);
        long torn = 0;
        for (int frame = 0; frame < 2; ++frame) {
            r.clear('.');
            for (int y = 0; y < 5; ++y) {
                r.draw_glyph(frame == 0 ? 5 : 8, y, '#');
                /* the display may scan the FRONT buffer at any moment */
                int col = -1;
                for (int yy = 0; yy < 5; ++yy)
                    for (int x = 0; x < 12; ++x)
                        if (db.front().at(x, yy) == '#') {
                            if (col == -1) col = x;
                            else if (col != x) ++torn;
                        }
            }
            r.present();
        }
        for (int y = 0; y < 5; ++y) std::printf("  front %s   back %s\n", grid_row(db.front(), y).c_str(),
                                                grid_row(db.back(), y).c_str());
        const bool swapped_not_copied = &db.front().at(0, 0) == front_storage && &db.back().at(0, 0) == back_storage;
        std::printf("frames presented %ld, torn rows observed %ld, buffers exchanged without copying: %s\n",
                    db.frames_presented, torn, swapped_not_copied ? "yes" : "no");
        CHECK(torn == 0 && db.frames_presented == 2, "no tear");
        CHECK(swapped_not_copied, "after two swaps each grid has its original storage again");
        CHECK(grid_row(db.front(), 0)[8] == '#' && grid_row(db.back(), 0)[5] == '#', "front B, back A");
    }

    example("12.16", "Animation driven by time, not by frame count");
    {
        std::printf("fps   frames in 1 s   advances by time   advances by frame count\n");
        const int rates[] = { 30, 60, 144 };
        std::size_t by_time[3], by_count[3];
        for (int k = 0; k < 3; ++k) {
            Animation a{ { 'a', 'b', 'c', 'd', 'e', 'f', 'g', 'h', 'i', 'j', 'k', 'l' }, 0.1f, 0.0f, 0 };
            std::size_t counted = 0;
            for (int f = 0; f < rates[k]; ++f) {
                a.update(1.0f / static_cast<float>(rates[k]));
                if ((f + 1) % 6 == 0) ++counted; /* the bug: "advance every 6 frames" */
            }
            by_time[k] = a.index;
            by_count[k] = counted;
            std::printf("%3d   %13d   %16zu   %23zu\n", rates[k], rates[k], a.index, counted);
        }
        CHECK(by_time[0] == 10 && by_time[1] == 10 && by_time[2] == 10, "10 advances at every rate");
        CHECK(by_count[0] == 5 && by_count[1] == 10 && by_count[2] == 24, "frame-count driven: 5, 10, 24");
    }

    example("12.17", "A long frame advances several animation frames");
    {
        Animation spin{ { '|', '/', '-', '\\' }, 0.1f, 0.0f, 0 };
        spin.update(0.35f);
        std::printf("after one 0.35 s frame: index %zu, glyph '%c', leftover %.3f s\n", spin.index, spin.current(),
                    double(spin.elapsed));
        Animation once{ { '|', '/', '-', '\\' }, 0.1f, 0.0f, 0 };
        once.elapsed += 0.35f;
        if (once.elapsed >= once.seconds_per_frame) { once.elapsed -= once.seconds_per_frame; once.index = (once.index + 1) % 4; }
        std::printf("with 'if' instead of 'while': index %zu, leftover %.3f s (behind by 2 frames)\n", once.index,
                    double(once.elapsed));
        CHECK(spin.index == 3 && spin.current() == '\\', "three advances");
        CHECK_CLOSE(spin.elapsed, 0.05, 1e-6, "leftover 0.05");
        CHECK(once.index == 1, "if advances once");
        CHECK_CLOSE(once.elapsed, 0.25, 1e-6, "if leftover 0.25");
    }

    example("12.18", "The animation phase stays small, so float is enough");
    {
        /* One hour at 60 fps: the exact answer is 36000 advances. */
        Animation a{ { '0', '1', '2', '3', '4', '5', '6', '7', '8', '9' }, 0.1f, 0.0f, 0 };
        long advances = 0;
        float clock = 0.0f;
        bool sub_exact = true;
        for (long f = 0; f < 216000; ++f) {
            std::size_t before = a.index;
            const float e = a.elapsed + 1.0f / 60.0f;
            if (e >= a.seconds_per_frame) /* Sterbenz: e - spf is exact */
                sub_exact = sub_exact && double(e - a.seconds_per_frame) == double(e) - double(a.seconds_per_frame);
            a.update(1.0f / 60.0f);
            if (a.index != before) ++advances;
            clock += 1.0f / 60.0f;
        }
        const double exact = 216000.0 / 60.0;
        std::printf("animation advances in one hour: %ld (exact 36000)\n", advances);
        std::printf("a float clock t += 1/60 after one hour reads %.3f s (exact %.0f s)\n", double(clock), exact);
        const float ulp_small = std::nextafter(0.0625f, 1.0f) - 0.0625f;
        const float ulp_big = std::nextafter(2048.0f, 4096.0f) - 2048.0f;
        std::printf("float spacing for values in [0.0625, 0.125): %.3g s; in [2048, 4096): %.3g s\n",
                    double(ulp_small), double(ulp_big));
        CHECK(double(ulp_small) == std::ldexp(1.0, -27) && double(ulp_big) == std::ldexp(1.0, -12), "2^-27, 2^-12");
        CHECK(sub_exact, "every subtraction elapsed - 0.1f is exact");
        CHECK_CLOSE(std::ldexp(1.0, -28), 3.7e-9, 0.01, "2^-28 = 3.7e-9");
        CHECK(216000 * std::ldexp(1.0, -28) < 0.0008 + 5e-5 && 216000 * std::ldexp(1.0, -28) < 0.01 * 0.1,
              "rounding bound 0.8 ms < 1% of a step");
        CHECK(std::labs(advances - 36000) <= 1, "phase accumulator within one advance");
        CHECK(std::fabs(double(clock) - exact) > 1.0, "the float clock is off by more than a second");
        CHECK(a.elapsed >= 0.0f && a.elapsed < 0.1f, "phase stays in [0, 0.1)");
    }

    /* ===================================================================== */
    /* 12.4 */
    example("12.19", "Stepping x and rounding y leaves gaps on steep lines");
    {
        Pixels shallow = line_round_x(0, 0, 7, 2), steep = line_round_x(0, 0, 2, 7);
        auto show = [](const char* name, const Pixels& px) {
            std::printf("%s %zu pixels:", name, px.size());
            for (auto [x, y] : px) std::printf(" (%d,%d)", x, y);
            std::printf("\n");
        };
        show("(0,0)-(7,2)", shallow);
        show("(0,0)-(2,7)", steep);
        std::printf("8-connected: %s / %s\n", eight_connected(shallow) ? "yes" : "no",
                    eight_connected(steep) ? "yes" : "no");
        CHECK(shallow.size() == 8 && steep.size() == 3, "8 and 3 pixels");
        CHECK(eight_connected(shallow) && !eight_connected(steep), "steep line has gaps");
        CHECK(line(0, 0, 2, 7).size() == 8, "Bresenham gives 8");
    }

    example("12.20", "The midpoint decision variable for (0,0)-(15,5)");
    {
        std::vector<int> trace;
        Pixels px = line_midpoint(0, 0, 15, 5, &trace);
        std::printf(" x:");
        for (int x = 0; x <= 7; ++x) std::printf("%4d", x);
        std::printf("\n d:");
        for (int x = 0; x <= 7; ++x) std::printf("%4d", trace[static_cast<std::size_t>(x)]);
        std::printf("\n y:");
        for (int x = 0; x <= 7; ++x) std::printf("%4d", px[static_cast<std::size_t>(x)].second);
        std::string steps = "step:";
        for (int x = 0; x <= 6; ++x) steps += trace[static_cast<std::size_t>(x)] > 0 ? " NE " : " E  ";
        while (steps.back() == ' ') steps.pop_back();
        std::printf("\n%s\n", steps.c_str());
        /* independent: d = 2*F(x+1, y+1/2) with F(x,y) = dy*x - dx*y */
        bool ok = true;
        for (std::size_t i = 0; i < px.size(); ++i) {
            const int x = px[i].first, y = px[i].second;
            ok = ok && trace[i] == 2 * 5 * (x + 1) - 15 * (2 * y + 1);
        }
        CHECK(ok, "d equals 2F at the midpoint every step");
        CHECK(trace[0] == -5 && trace[1] == 5 && trace[2] == -15, "first three d values");
        CHECK(px == line(0, 0, 15, 5), "midpoint = all-octant line here");
    }

    example("12.21", "Bresenham's line in the framebuffer");
    {
        ConsoleRenderer fb(16, 6);
        fb.clear('.');
        draw_line(fb, 0, 0, 15, 5, '*');
        std::string out = capture([&] { fb.present(); });
        std::cout << out;
        /* run lengths per row */
        int runs[6] = { 0, 0, 0, 0, 0, 0 };
        for (auto [x, y] : line(0, 0, 15, 5)) ++runs[y];
        std::printf("pixels per row: %d %d %d %d %d %d\n", runs[0], runs[1], runs[2], runs[3], runs[4], runs[5]);
        /* agreement with the midpoint routine over the whole first octant */
        long same = 0, same_ne = 0, total = 0, differ_with_tie = 0;
        for (int dx = 0; dx <= 12; ++dx)
            for (int dy = 0; dy <= dx; ++dy) {
                ++total;
                const bool eq = line_midpoint(0, 0, dx, dy) == line(0, 0, dx, dy);
                same += eq;
                same_ne += line_midpoint(0, 0, dx, dy, nullptr, true) == line(0, 0, dx, dy);
                bool tie = false;
                for (int t = 1; t < dx; ++t) tie = tie || (2 * dy * t) % (2 * dx) == dx;
                differ_with_tie += !eq && tie;
            }
        std::printf("first-octant lines in a 13x13 box: %ld\n", total);
        std::printf("identical to the all-octant line(): %ld with E on a tie, %ld with NE on a tie\n", same,
                    same_ne);
        CHECK(runs[0] == 2 && runs[1] == 3 && runs[4] == 3 && runs[5] == 2, "runs 2 3 3 3 3 2");
        CHECK(total == 91 && same == 63 && same_ne == 91, "routines agree except on ties");
        CHECK(differ_with_tie == 28, "every disagreement is a line with a tie");
    }

    example("12.22", "An exhaustive property test");
    {
        LineStats s = exhaustive(line);
        std::printf("%ld lines: pixel count != max(|dx|,|dy|)+1: %ld, gaps: %ld, pixels > 0.5 from the ideal "
                    "line: %ld, a->b differs from b->a: %ld\n",
                    s.lines, s.bad_count, s.gaps, s.bad_dev, s.asym);
        CHECK(s.lines == 625 && s.bad_count == 0 && s.gaps == 0 && s.bad_dev == 0, "properties hold");
        CHECK(s.asym == 224, "224 direction-dependent lines");
    }

    example("12.23", "A tie broken two ways");
    {
        Pixels fwd = line(0, 0, 4, 1), back = line(4, 1, 0, 0);
        std::reverse(back.begin(), back.end());
        auto show = [](const char* name, const Pixels& px) {
            std::printf("%s", name);
            for (auto [x, y] : px) std::printf(" (%d,%d)", x, y);
            std::printf("\n");
        };
        show("(0,0)->(4,1):         ", fwd);
        show("(4,1)->(0,0) reversed:", back);
        ConsoleRenderer fb(5, 2);
        fb.clear('.');
        for (auto [x, y] : fwd) fb.draw_glyph(x, y, 'a'); /* only a->b: 'a' */
        for (auto [x, y] : back) {                         /* only b->a: 'b', both: '*' */
            const bool both = std::find(fwd.begin(), fwd.end(), std::pair(x, y)) != fwd.end();
            fb.draw_glyph(x, y, both ? '*' : 'b');
        }
        std::string out = capture([&] { fb.present(); });
        std::cout << out;
        std::set<std::pair<int, int>> uni(fwd.begin(), fwd.end());
        uni.insert(back.begin(), back.end());
        std::printf("cells lit by the two directions together: %zu (one line needs %zu)\n", uni.size(), fwd.size());
        CHECK(fwd != back && uni.size() == 6 && fwd.size() == 5, "tie at x = 2 differs");
        CHECK(max_deviation(fwd, 0, 0, 4, 1) == 0.5 && max_deviation(back, 0, 0, 4, 1) == 0.5, "both exactly 1/2");
    }

    example("12.24", "Canonical endpoints make lines symmetric");
    {
        LineStats s = exhaustive(line_canonical);
        std::printf("%ld lines: pixel count != max(|dx|,|dy|)+1: %ld, gaps: %ld, pixels > 0.5 from the ideal "
                    "line: %ld, a->b differs from b->a: %ld\n",
                    s.lines, s.bad_count, s.gaps, s.bad_dev, s.asym);
        CHECK(s.lines == 625 && s.bad_count == 0 && s.gaps == 0 && s.bad_dev == 0 && s.asym == 0, "symmetric");
    }

    example("12.25", "Two triangles sharing an edge: the top-left rule");
    {
        /* Square [0,8]x[0,8] split along the diagonal (0,0)-(8,8);
         * doubled coordinates. */
        std::array<std::pair<long, long>, 3> t1 = { { { 0, 0 }, { 16, 0 }, { 16, 16 } } };
        std::array<std::pair<long, long>, 3> t2 = { { { 0, 0 }, { 16, 16 }, { 0, 16 } } };
        const char* names[] = { "inclusive (e >= 0)", "exclusive (e > 0) ", "top-left rule     " };
        long doubles[3], holes[3];
        for (int rule = 0; rule < 3; ++rule) {
            Grid<int> hits(8, 8, 0);
            raster_triangle(hits, t1, rule);
            raster_triangle(hits, t2, rule);
            long d = 0, h = 0, once = 0;
            for (int y = 0; y < 8; ++y)
                for (int x = 0; x < 8; ++x) {
                    d += hits.at(x, y) > 1;
                    h += hits.at(x, y) == 0;
                    once += hits.at(x, y) == 1;
                }
            doubles[rule] = d;
            holes[rule] = h;
            std::printf("%s  drawn twice %2ld   never drawn %2ld   exactly once %2ld\n", names[rule], d, h, once);
        }
        CHECK(doubles[0] == 8 && holes[0] == 0, "inclusive draws the diagonal twice");
        CHECK(doubles[1] == 0 && holes[1] == 8, "exclusive leaves a crack");
        CHECK(doubles[2] == 0 && holes[2] == 0, "top-left: each pixel exactly once");
    }

    example("12.26", "Point sampling makes a thin object flicker");
    {
        /* A 0.4-pixel-wide object [p, p + 0.4) moves 0.25 pixel per frame. */
        std::printf("frame:            ");
        for (int k = 0; k < 8; ++k) std::printf("%5d", k);
        std::printf("\npixels lit:       ");
        int lit[8];
        double cover[8];
        for (int k = 0; k < 8; ++k) {
            const double p = 0.25 * k;
            lit[k] = 0;
            cover[k] = 0.0;
            for (int i = 0; i < 4; ++i) {
                const double c = i + 0.5;
                lit[k] += (p <= c && c < p + 0.4);
                cover[k] += std::max(0.0, std::min(p + 0.4, i + 1.0) - std::max(p, double(i)));
            }
            std::printf("%5d", lit[k]);
        }
        std::printf("\ntotal coverage:   ");
        for (int k = 0; k < 8; ++k) std::printf("%5.2f", cover[k]);
        std::printf("\n");
        const int want[8] = { 0, 1, 1, 0, 0, 1, 1, 0 };
        bool ok = true, ok2 = true;
        for (int k = 0; k < 8; ++k) {
            ok = ok && lit[k] == want[k];
            ok2 = ok2 && std::fabs(cover[k] - 0.4) < 1e-12;
        }
        CHECK(ok, "flicker pattern 0 1 1 0 0 1 1 0");
        CHECK(ok2, "area coverage constant 0.4");
    }

    example("12.27", "Supersampled coverage of a one-pixel-wide line");
    {
        const int W = 20, H = 10, S = 8;
        const double ax = 2, ay = 2, bx = 17, by = 7;
        const double L = std::hypot(bx - ax, by - ay);
        auto dist = [&](double px, double py) { /* to the segment */
            double t = ((px - ax) * (bx - ax) + (py - ay) * (by - ay)) / (L * L);
            t = std::clamp(t, 0.0, 1.0);
            return std::hypot(px - (ax + t * (bx - ax)), py - (ay + t * (by - ay)));
        };
        const char* ramp = " .:-=+*#%@";
        double total = 0.0;
        ConsoleRenderer fb(W, H);
        fb.clear(' ');
        for (int y = 0; y < H; ++y)
            for (int x = 0; x < W; ++x) {
                int in = 0;
                for (int j = 0; j < S; ++j)
                    for (int i = 0; i < S; ++i)
                        in += dist(x - 0.5 + (i + 0.5) / S, y - 0.5 + (j + 0.5) / S) <= 0.5;
                const double c = double(in) / (S * S);
                total += c;
                fb.draw_glyph(x, y, ramp[static_cast<int>(std::lround(c * 9))]);
            }
        std::string out = capture([&] { fb.present(); });
        std::cout << out;
        const double area = L * 1.0 + 3.14159265358979323846 / 4.0;
        std::printf("area of the stroke L + pi/4 = %.3f\n", area);
        std::printf("samples per pixel   sum of coverage   error\n");
        double errs[4];
        int k = 0;
        for (int s : { 4, 8, 16, 32 }) {
            long in = 0;
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x)
                    for (int j = 0; j < s; ++j)
                        for (int i = 0; i < s; ++i)
                            in += dist(x - 0.5 + (i + 0.5) / s, y - 0.5 + (j + 0.5) / s) <= 0.5;
            const double sum = double(in) / (s * s);
            errs[k++] = (sum - area) / area;
            std::printf("%5d (%2dx%-2d)      %15.3f   %+5.1f%%\n", s * s, s, s, sum, 100.0 * (sum - area) / area);
        }
        CHECK_CLOSE(total, area, 0.01, "8x8 coverage sums to the stroke's area within 1%");
        CHECK(errs[0] > 0 && errs[1] < 0 && errs[2] > 0 && errs[3] < 0, "error changes sign at every step");
        CHECK(std::fabs(errs[2]) > 0.8 * std::fabs(errs[1]), "16x16 barely improves on 8x8");
        CHECK(std::fabs(errs[3]) < 0.002 && std::fabs(errs[0]) > 0.02 && std::fabs(errs[2]) > 0.005,
              "error shrinks irregularly: 4x4 off by >2%, 16x16 by >0.5%, 32x32 by <0.2%");
        CHECK_CLOSE(L, std::sqrt(250.0), 1e-12, "L = sqrt(250)");
        CHECK(frame_at(out, 2, 2) != ' ' && frame_at(out, 17, 7) != ' ', "endpoints covered");
    }

    /* ===================================================================== */
    std::printf("\n--- Exercise answers\n");
    {
        /* Ex 12.2: sizeof with a 16-bit glyph framebuffer (Grid<char16_t>) is still 40. */
        std::printf("12.2: %zu %zu\n", sizeof(Grid<char16_t>), sizeof(void*) + sizeof(Grid<char16_t>));
        CHECK(sizeof(Grid<char16_t>) == 32, "Ex 12.2");

        /* Ex 12.4: draw_scene on a 40x10 renderer: width 41, height 42, glyph 42, total 128 */
        {
            ConsoleRenderer c(40, 10);
            CountingRenderer k(c);
            capture([&] { draw_scene(k, 8, '|'); });
            std::printf("12.4: %ld %ld %ld %ld\n", k.widths, k.heights, k.glyphs, k.total());
            CHECK(k.widths == 41 && k.heights == 42 && k.glyphs == 42 && k.total() == 128, "Ex 12.4");
        }

        /* Ex 12.5: vtable offset of a function added after height(): 64 */
        std::printf("12.5: %d\n", 16 + 8 * 6);
        CHECK(16 + 8 * 6 == 64, "Ex 12.5");

        /* Ex 12.7: counter outside camera vs inside: both 68 calls; the camera
         * inside a counter of draw_glyph calls only clipped ones differ. */
        {
            ConsoleRenderer c(20, 5);
            CountingRenderer inner(c);
            CameraRenderer cam(inner, 6, 0);
            capture([&] { draw_scene(cam, 8, '|'); });
            std::printf("12.7: %ld\n", inner.total());
            CHECK(inner.total() == 68, "Ex 12.7");
        }

        /* Ex 12.8: decorators with reference members are not copy-assignable */
        std::printf("12.8: %d %d\n", int(std::is_copy_assignable_v<CountingRenderer>),
                    int(std::is_copy_constructible_v<CountingRenderer>));
        CHECK(!std::is_copy_assignable_v<CountingRenderer> && std::is_copy_constructible_v<CountingRenderer>,
              "Ex 12.8");

        /* Ex 12.11: frame bytes for a W x H ConsoleRenderer: (H + 2) * (W + 5) */
        {
            ConsoleRenderer c(80, 25);
            std::string f = capture([&] { c.present(); });
            std::printf("12.11: %zu\n", f.size());
            CHECK(f.size() == 27u * 85u && f.size() == 2295, "Ex 12.11");
        }

        /* Ex 12.12: index of (x, y) in a W-wide grid; (7, 2) in 20-wide is 47 */
        {
            Grid<char> g(20, 5, ' ');
            std::printf("12.12: %td\n", &g.at(7, 2) - &g.at(0, 0));
            CHECK(&g.at(7, 2) - &g.at(0, 0) == 47, "Ex 12.12");
        }

        /* Ex 12.14: double buffer without clear shows the frame from two presents ago */
        {
            DoubleBufferedRenderer db(6, 1);
            IRenderer& r = db;
            r.clear('.');
            r.present();
            r.clear('.');
            r.present(); /* both buffers '.' */
            r.draw_glyph(1, 0, 'A');
            r.present(); /* frame 3: A at 1 */
            r.draw_glyph(3, 0, 'B');
            r.present(); /* frame 4 drawn without clear: back held frame 2 ('.') */
            r.draw_glyph(5, 0, 'C');
            r.present(); /* frame 5: back held frame 3 (A) */
            std::printf("12.14: %s\n", grid_row(db.front(), 0).c_str());
            CHECK(grid_row(db.front(), 0) == ".A...C", "Ex 12.14");
        }

        /* Ex 12.16: frames of 1/30 s, 3 per animation frame of 0.1 s; at dt
         * 0.25 s two advances per frame and leftover alternates. */
        {
            Animation a{ { '|', '/', '-', '\\' }, 0.1f, 0.0f, 0 };
            a.update(0.25f);
            std::size_t i1 = a.index;
            a.update(0.25f);
            std::printf("12.16: %zu %zu\n", i1, a.index);
            CHECK(i1 == 2 && a.index == 1, "Ex 12.16: 2 then 5 mod 4 = 1");
        }

        /* Ex 12.19: Bresenham pixel count for (3,-2)-(-5,4): max(8,6)+1 = 9 */
        std::printf("12.19: %zu\n", line(3, -2, -5, 4).size());
        CHECK(line(3, -2, -5, 4).size() == 9, "Ex 12.19");

        /* Ex 12.20: midpoint error e = 2(dy x - dx y) at each chosen pixel lies
         * in (-dx, dx] with the E-on-tie rule; d lies in [-2dx, 2dx). */
        {
            bool e_ok = true, d_ok = true, e_hits_dx = false;
            for (int dx = 1; dx <= 30; ++dx)
                for (int dy = 0; dy <= dx; ++dy) {
                    std::vector<int> tr;
                    Pixels px = line_midpoint(0, 0, dx, dy, &tr);
                    for (std::size_t i = 0; i < px.size(); ++i) {
                        const int e = 2 * (dy * px[i].first - dx * px[i].second);
                        e_ok = e_ok && e > -dx && e <= dx;
                        e_hits_dx = e_hits_dx || e == dx;
                        d_ok = d_ok && tr[i] > -2 * dx && tr[i] < 2 * dx;
                    }
                }
            std::printf("12.20: %d %d %d\n", int(e_ok), int(d_ok), int(e_hits_dx));
            CHECK(e_ok && d_ok && e_hits_dx, "Ex 12.20");
        }

        /* Ex 12.21: the number of lines in the 25x25 test that contain a tie:
         * a line from (0,0) is direction-dependent iff it has a tie. */
        {
            long ties = 0;
            bool iff = true;
            for (int x1 = -12; x1 <= 12; ++x1)
                for (int y1 = -12; y1 <= 12; ++y1) {
                    const int a = std::abs(x1), b = std::abs(y1);
                    const int major = std::max(a, b), minor = std::min(a, b);
                    bool tie = false;
                    for (int t = 1; t < major; ++t)
                        if ((2 * minor * t) % (2 * major) == major) tie = true;
                    ties += tie;
                    Pixels f = line(0, 0, x1, y1), bk = line(x1, y1, 0, 0);
                    std::reverse(bk.begin(), bk.end());
                    iff = iff && ((f != bk) == tie);
                }
            std::printf("12.21: %ld\n", ties);
            CHECK(ties == 224 && iff, "Ex 12.21: a line is asymmetric exactly when it has a tie");
        }

        /* Ex 12.23: pixel-centre samples of a 0.4-wide object: average lit
         * over a period equals coverage 0.4 */
        {
            int lit = 0;
            for (int k = 0; k < 400; ++k) {
                const double p = 0.01 * k; /* one pixel of travel per 100 frames */
                for (int i = 0; i < 6; ++i) {
                    const double c = i + 0.5;
                    lit += (p <= c + 1e-9 && c < p + 0.4 - 1e-9);
                }
            }
            std::printf("12.23: %.2f\n", lit / 400.0);
            CHECK_CLOSE(lit / 400.0, 0.4, 0.03, "Ex 12.23");
        }
    }

    return book_finish(12);
}
