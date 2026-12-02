#include <cstdio>
struct Vec2{float x=0,y=0;};
static Vec2& operator+=(Vec2& a, Vec2 b){a.x+=b.x;a.y+=b.y;return a;}
int main(){Vec2 a{1,2};(a+=a)+=a;std::printf("%g %g\n",a.x,a.y);}
