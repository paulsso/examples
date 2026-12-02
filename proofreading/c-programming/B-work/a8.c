#include <ctype.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static bool pal(const char *s, int guard){
    size_t i = 0, j = strlen(s);
    if (j == 0) return true;
    j--;
    while (i < j) {
        while (i < j && !isalnum((unsigned char)s[i])) i++;
        while (i < j && !isalnum((unsigned char)s[j])) j--;
        if (tolower((unsigned char)s[i]) != tolower((unsigned char)s[j])) return false;
        i++;
        if (guard) { if (j > 0) j--; } else j--;
    }
    return true;
}
int main(int argc, char **argv){ char *p = malloc(3); memcpy(p, "a!", 3);
  printf("guarded %d\n", pal(p,1)); fflush(stdout); printf("unguarded %d\n", pal(p,0)); free(p); return 0; }
