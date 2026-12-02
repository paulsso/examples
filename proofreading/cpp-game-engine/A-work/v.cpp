struct Vec2{float x,y;};
__attribute__((noinline)) float dot_val(Vec2 a, Vec2 b){return a.x*b.x+a.y*b.y;}
__attribute__((noinline)) float dot_ref(const Vec2& a, const Vec2& b){return a.x*b.x+a.y*b.y;}
float call_val(float x,float y){Vec2 a{x,y};return dot_val(a,a);}
float call_ref(float x,float y){Vec2 a{x,y};return dot_ref(a,a);}
struct HoldsRef{int& r;}; int f(HoldsRef h){return h.r;}
