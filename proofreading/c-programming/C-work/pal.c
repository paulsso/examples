#include <ctype.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
static bool pal(const char *s, int guard){
    size_t i = 0, j = strlen(s);
    if (j == 0) return true;
    j--;
    while (i < j) {
        while (i < j && !isalnum((unsigned char)s[i])) i++;
        while (i < j && !isalnum((unsigned char)s[j])) j--;
        if (tolower((unsigned char)s[i]) != tolower((unsigned char)s[j])) return false;
        i++;
        if (!guard || j > 0) j--;
    }
    return true;
}
int main(int argc,char**argv){ char *h=malloc(3); memcpy(h,"a!",3);
  printf("guarded: %d\n", pal(h,1)); fflush(stdout); printf("unguarded: %d\n", pal(h,0)); free(h); }
