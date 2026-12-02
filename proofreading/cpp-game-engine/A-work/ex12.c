#include <stdlib.h>
struct Enemy { int hp; };
int main(void)
{
    int *hp = (int *)malloc(4 * sizeof *hp);
    char tag[4] = "orc";
    const char *name = "slime";
    int fresh = 1, kind = 2;
    free(hp);
}
