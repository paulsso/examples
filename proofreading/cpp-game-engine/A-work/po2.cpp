#include <string>
template <typename T> T c2(T v, int, int){return v;}
std::string s = c2(std::string("z"), std::string("a"), std::string("b"));
