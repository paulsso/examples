#include <stdint.h>
int f(uint8_t c){ return ~c == 0xF0; }
int g(unsigned x){ return __builtin_popcount(x); }
unsigned r(unsigned x, unsigned n){ return (x << (n & 31)) | (x >> ((32 - n) & 31)); }
