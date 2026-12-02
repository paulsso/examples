#include <queue>
#include <tuple>
#include <vector>
#include <cstdio>
#include <functional>
using E = std::tuple<int,int,int>;
int main(){
  std::priority_queue<E, std::vector<E>, std::greater<E>> open;
  open.emplace(7,1,1);
  const auto& [f,x,y] = open.top();
  open.pop();
  std::printf("%d %d %d size %zu\n", f, x, y, open.size());
}
