/*
 * ============================================================================
 *  theory_devirt.cpp — what the optimizer does to virtual calls (THEORY Ch. 5)
 * ============================================================================
 *
 *  Never executed. `make theory` compiles it with -O2 -S into
 *  theory_devirt.s, and theory_examples asserts on the instructions:
 *
 *    area_via_base      unknown dynamic type      -> indirect jump via vtable
 *    area_via_final     static type is `final`    -> devirtualized + inlined
 *    area_via_nonfinal  could be overridden       -> speculative devirtualization:
 *                                                    compare the vtable slot with
 *                                                    Square::area, inline on a hit,
 *                                                    indirect call on a miss
 *    area_local_object  dynamic type known locally -> constant-folded (9.0f)
 *
 *  extern "C" keeps the labels unmangled for the checker.
 * ============================================================================
 */

struct Shape {
    virtual ~Shape() = default;
    virtual float area() const = 0;
};

struct Circle final : Shape {
    float r = 1;
    float area() const override { return 3.14159265f * r * r; }
};

struct Square : Shape {
    float s = 1;
    float area() const override { return s * s; }
};

extern "C" {

float area_via_base(const Shape* s) { return s->area(); }

float area_via_final(const Circle* c) { return c->area(); }

float area_via_nonfinal(const Square* s) { return s->area(); }

float area_local_object()
{
    Square sq;
    sq.s = 3;
    const Shape& r = sq;
    return r.area();
}

} // extern "C"
