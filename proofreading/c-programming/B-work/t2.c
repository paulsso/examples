#include <stddef.h>
int *broken_range(size_t n){ int arr[16]; for (size_t i=0;i<n&&i<16;i++) arr[i]=(int)i; return arr; }
