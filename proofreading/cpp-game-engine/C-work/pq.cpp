#include <queue>
#include <tuple>
#include <vector>
#include <cstdio>
#include <functional>
int main(){ using E=std::tuple<int,int,int>; std::priority_queue<E,std::vector<E>,std::greater<E>> q; q.emplace(7,1,1);
 const auto& [f,x,y]=q.top(); q.pop(); std::printf("%d %d %d\n",f,x,y); }
