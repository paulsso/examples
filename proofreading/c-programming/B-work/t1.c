#include <stdio.h>
long f(int arr[10]);
long f(int arr[10]) { long s=0; for (int i=0;i<10;i++) s+=arr[i]; return s; }
int main(void){ int a[5]={0}; printf("%ld\n", f(a)); return 0; }
