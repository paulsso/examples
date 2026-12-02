#include <string>
template <typename T> T c1(T v, T, T){return v;}
template <typename T> T c2(T v, int, int){return v;}
double a = c2(2.5, 1.5, 0.5);
std::string s = c1(std::string("z"), std::string("a"), std::string("b"));
