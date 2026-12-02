#include <stdlib.h>
struct Enemy { int hp; };
int main(void)
{
    int *hp = malloc(4 * sizeof *hp);   /* void* converts implicitly in C   */
    char tag[3] = "orc";                /* no room for '\0': legal in C     */
    char *name = "slime";               /* literal is char[6] in C          */
    int new = 1, class = 2;             /* keywords in C++                  */
    free(hp);
}
