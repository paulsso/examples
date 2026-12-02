#include <ctype.h>
#include <stdbool.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
static bool pal_noguard(const char *s)
{
    size_t i = 0, j = strlen(s);
    if (j == 0) return true;
    j--;
    while (i < j) {
        while (i < j && !isalnum((unsigned char)s[i])) i++;
        while (i < j && !isalnum((unsigned char)s[j])) j--;
        if (tolower((unsigned char)s[i]) != tolower((unsigned char)s[j])) return false;
        if (j <= i) printf("guard needed: i=%zu j=%zu\n", i, j);
        i++;
        j--;
    }
    return true;
}
int main(void){ char *s = malloc(3); strcpy(s, "a!"); printf("%d\n", pal_noguard(s)); free(s); return 0; }
