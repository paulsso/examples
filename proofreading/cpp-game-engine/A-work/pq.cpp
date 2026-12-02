#include <queue>
#include <tuple>
#include <cstdio>
#include <vector>
#include <functional>
using E=std::tuple<int,int,int>;
int main(){std::priority_queue<E,std::vector<E>,std::greater<E>> open; open.emplace(7,1,1);
const auto& [f,x,y]=open.top(); open.pop(); std::printf("%d %d %d %zu\n",f,x,y,open.size());}
