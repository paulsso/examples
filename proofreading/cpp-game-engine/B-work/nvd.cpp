#include <memory>
#include <vector>
struct I { virtual void f() = 0; ~I() = default; };
struct C final : I { std::vector<char> v = std::vector<char>(100); int a=0,b=0; void f() override {} };
int main(){ std::unique_ptr<I> r = std::make_unique<C>(); }
