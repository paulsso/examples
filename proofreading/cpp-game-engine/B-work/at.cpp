#include <atomic>
std::atomic<int> x; std::atomic<long> c;
void st(){ x.store(1); }
void fa(){ c.fetch_add(1); }
long fb(){ return c.fetch_add(1); }
void rel(){ x.store(1, std::memory_order_release);}
int ld(){ return x.load(); }
