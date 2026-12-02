#include <cstdio>
int main(){ float e=0, s=0.1f; int idx=0; for(int k=0;k<2;k++){ e+=0.25f; while(e>=s){e-=s; idx=(idx+1)%4;} std::printf("idx %d e %.9g\n", idx, e);} }
