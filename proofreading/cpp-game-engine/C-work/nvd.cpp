#include <memory>
#include <vector>
struct I { ~I() = default; virtual void f() = 0; };
struct C final : I { std::vector<char> v = std::vector<char>(100); void f() override {} };
int main() { std::unique_ptr<I> r = std::make_unique<C>(); }
