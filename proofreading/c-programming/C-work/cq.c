int t(const int m[3][3]){return m[0][0];}
int main(void){int a[3][3]={{0}}; const int (*p)[3]=a; return t(a)+p[0][0];}
