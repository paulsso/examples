#include <cstdio>
int main(){ float e=0, s=0.1f; int idx=0;
 for(int c=0;c<2;c++){ e+=0.25f; while(e>=s){e-=s; idx++;} std::printf("idx %d e %.10g\n", idx%4, e);} }
