#define main course_main
#include "/home/user/examples/cpp-game-engine/main.cpp"
#undef main
void viaBase(IRenderer& r){ r.draw_glyph(1,2,'x'); }
void viaFinal(ConsoleRenderer& r){ r.draw_glyph(1,2,'x'); }
int main(){}
