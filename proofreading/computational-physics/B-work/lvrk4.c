#include <stdio.h>
#include <math.h>
static void f(const double*y,double*d){d[0]=y[0]-y[0]*y[1];d[1]=y[0]*y[1]-y[1];}
static double H(const double*y){return y[0]-log(y[0])+y[1]-log(y[1]);}
int main(void){
 double hs[]={0.2,0.1,0.05};
 for(int k=0;k<3;k++){double h=hs[k],y[2]={2,1},H0=H(y);long n=(long)llround(2000/h);
  printf("h=%g:",h);
  for(long i=1;i<=n;i++){double k1[2],k2[2],k3[2],k4[2],t[2];
   f(y,k1);for(int j=0;j<2;j++)t[j]=y[j]+h/2*k1[j];f(t,k2);for(int j=0;j<2;j++)t[j]=y[j]+h/2*k2[j];f(t,k3);for(int j=0;j<2;j++)t[j]=y[j]+h*k3[j];f(t,k4);
   for(int j=0;j<2;j++)y[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
   if(i==(long)llround(500/h)||i==(long)llround(1000/h)||i==n||i==(long)llround(40/h))printf("  t=%g %.4e",i*h,H(y)-H0);}
  printf("\n");}
}
