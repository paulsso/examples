#include <atomic>
std::atomic<int> x, y;
void st() { x.store(1); }
int ld() { return y.load(std::memory_order_acquire); }
void inc() { x.fetch_add(1, std::memory_order_relaxed); }
int incr() { return x.fetch_add(1, std::memory_order_relaxed); }
