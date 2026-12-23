// NMA inconsistency tests, two-arm studies. Reads config on stdin.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define ME 90
#define MB 50
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nx(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static double U(){return ((nx()>>11)+0.5)/9007199254740992.0;}
static double N(){static int h=0;static double g;if(h){h=0;return g;}double u=U(),v=U(),r=sqrt(-2*log(u));g=r*sin(2*M_PI*v);h=1;return r*cos(2*M_PI*v);}
static void seed(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t x=z;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;s[i]=x^(x>>31);}}
// upper chi2 tail, integer df
static double pchi(double q,int d){ if(d<=0)return 1; if(q<=0)return 1; double h=q/2;
  if(d%2==0){double t=exp(-h),sum=t;for(int i=1;i<d/2;i++){t*=h/i;sum+=t;}return sum>1?1:sum;}
  double sum=erfc(sqrt(h)),t=exp(-h)*sqrt(h)/tgamma(1.5);for(int i=0;i<(d-1)/2;i++){sum+=t;t*=h/(i+1.5);}return sum>1?1:sum;}
int main(int c,char**v){
 int E,B,T,L; // edges, cycle rank, triangle rank, blocks
 int K[ME],blk[ME];static double C[MB][ME];int bdf[ME];
 double tau,shift[ME],om,slo,shi;int R;unsigned long sd;int est,dump=c>1;
 while(scanf("%d %d %d %d",&E,&B,&T,&L)==4){
  for(int e=0;e<E;e++)scanf("%d",K+e);
  for(int e=0;e<E;e++)scanf("%d",blk+e);
  for(int l=0;l<L;l++)scanf("%d",bdf+l);
  for(int b=0;b<B;b++)for(int e=0;e<E;e++)scanf("%lf",&C[b][e]);
  for(int e=0;e<E;e++)scanf("%lf",shift+e);
  if(scanf("%lf %lf %lf %lf %d %d %lu",&tau,&om,&slo,&shi,&est,&R,&sd)!=7)return 1;
  seed(sd);
  // outputs per rep (binary float): Qtot p, curl p, harm p, minp node, nblock min p
  float *out=malloc(R*5*sizeof(float));
  for(int r=0;r<R;r++){
   double y[ME],V[ME],yy[ME][64],vv[ME][64];double Qw=0,Cw=0;int dfw=0;
   for(int e=0;e<E;e++){double mu=shift[e]+(om>0?om*N():0);double sw=0,sw2=0,swy=0;
     for(int k=0;k<K[e];k++){double se=slo+(shi-slo)*U();double x=mu+(tau>0?tau*N():0)+se*N();yy[e][k]=x;vv[e][k]=se*se;double w=1/(se*se);sw+=w;sw2+=w*w;swy+=w*x;}
     double m=swy/sw;for(int k=0;k<K[e];k++)Qw+=(yy[e][k]-m)*(yy[e][k]-m)/vv[e][k];dfw+=K[e]-1;Cw+=sw-sw2/sw;}
   double t2=est&&dfw>0?(Qw-dfw)/Cw:0;if(t2<0)t2=0; if(est==2)t2=tau*tau;
   for(int e=0;e<E;e++){double sw=0,swy=0;for(int k=0;k<K[e];k++){double w=1/(vv[e][k]+t2);sw+=w;swy+=w*yy[e][k];}y[e]=swy/sw;V[e]=1/sw;}
   double A[MB][MB],Lc[MB][MB]={{0}},z[MB];
   for(int i=0;i<B;i++)for(int j=0;j<=i;j++){double a=0;for(int e=0;e<E;e++)a+=C[i][e]*V[e]*C[j][e];A[i][j]=a;}
   double Qt=0,Qc=0;static double M[MB][ME];
   for(int i=0;i<B;i++){for(int j=0;j<=i;j++){double a=A[i][j];for(int k=0;k<j;k++)a-=Lc[i][k]*Lc[j][k];Lc[i][j]=i==j?sqrt(a):a/Lc[j][j];}
     double a=0;for(int e=0;e<E;e++)a+=C[i][e]*y[e];for(int k=0;k<i;k++)a-=Lc[i][k]*z[k];z[i]=a/Lc[i][i];
     for(int e=0;e<E;e++){double m=C[i][e];for(int k=0;k<i;k++)m-=Lc[i][k]*M[k][e];M[i][e]=m/Lc[i][i];}
     Qt+=z[i]*z[i];if(i<T)Qc+=z[i]*z[i];}
   double pmin=1;int m=0;double qb[ME]={0};
   for(int e=0;e<E;e++){double n=0,d=0;for(int i=0;i<B;i++){n+=M[i][e]*z[i];d+=M[i][e]*M[i][e];}
     if(d>1e-9){m++;double p=erfc(fabs(n)/sqrt(d)/sqrt(2));if(p<pmin)pmin=p;qb[blk[e]]+=n*n*V[e];}}
   double pb=1;for(int l=0;l<L;l++)if(bdf[l]>0){double p=pchi(qb[l],bdf[l]);if(p<pb)pb=p;}
   if(dump&&r==0){fprintf(stderr,"D");for(int e=0;e<E;e++)fprintf(stderr," %.15g %.15g",y[e],V[e]);fprintf(stderr," Q %.12g %.12g node %.12g blk",Qt,Qc,pmin);for(int l=0;l<L;l++)fprintf(stderr," %.12g",qb[l]);fprintf(stderr,"\n");}
   out[5*r]=pchi(Qt,B);out[5*r+1]=T?pchi(Qc,T):1;out[5*r+2]=B-T?pchi(Qt-Qc,B-T):1;out[5*r+3]=pmin;out[5*r+4]=pb;}
  fwrite(out,sizeof(float),5*R,stdout);fflush(stdout);free(out);
 }}
