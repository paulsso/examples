int alias(int *i, float *f) { *i = 1; *f = 2.0f; return *i; }
int sid(struct S{char n[32]; int id; double g;} s){return s.id;}
#include <stdint.h>
uint32_t load_le32(const unsigned char *p){ return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24; }
