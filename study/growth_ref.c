/* Independent reference: 2A -> B at c/V(t), B -> 2A at k, V = exp(g (t - tb)), optional division with
   binomial halving. Direct method with thinning: a1 only falls while V grows, so a1(now) + a2 bounds the rate
   until the next division. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
static uint64_t s[4];
static inline uint64_t rotl(uint64_t v,int k){return (v<<k)|(v>>(64-k));}
static uint64_t nxt(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static double U(void){return ((nxt()>>11)+0.5)*0x1.0p-53;}
static long bin(long n){long k=0;for(long i=0;i<n;++i)k+=U()<0.5;return k;}
int main(int argc,char**argv){
  long A0=atol(argv[1]); double c=atof(argv[2]),k=atof(argv[3]),g=atof(argv[4]),T=atof(argv[5]); int K=atoi(argv[6]),DIV=atoi(argv[7]);
  s[0]=12345;s[1]=678910;s[2]=111;s[3]=999;
  double sa=0,qa=0,sb=0,qb=0;
  for(int it=0;it<K;++it){
    long A=A0,B=0; double t=0,tb=0,tcyc=log(2)/g,tdiv=DIV?tcyc:INFINITY;
    for(;;){
      double V=exp(g*(t-tb)), a1=c/V*A*(A-1)*0.5, a2=k*B, ab=a1+a2;
      double tn=ab>0?t-log(U())/ab:INFINITY, lim=fmin(tdiv,T);
      if(tn>=lim){ t=lim; if(t>=T)break; A=bin(A);B=bin(B);tb=tdiv;tdiv+=tcyc; continue; }
      t=tn; V=exp(g*(t-tb));
      double r=U()*ab, b1=c/V*A*(A-1)*0.5;
      if(r<b1){A-=2;B++;} else if(r<b1+a2){A+=2;B--;}
    }
    sa+=A;qa+=(double)A*A;sb+=B;qb+=(double)B*B;
  }
  double ma=sa/K,mb=sb/K; printf("%.8g %.8g %.8g %.8g\n",ma,qa/K-ma*ma,mb,qb/K-mb*mb); return 0;}
