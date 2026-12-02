#include <memory>
#include <vector>
#include <utility>
int main(){ auto p = std::make_unique<int>(1); p.release(); std::vector<int> v; std::move(v); }
