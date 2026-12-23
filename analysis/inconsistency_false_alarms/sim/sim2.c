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

static double bcf(double a,double b,double x){double c=1,d=1-(a+b)*x/(a+1);if(fabs(d)<1e-300)d=1e-300;d=1/d;double h=d;
 for(int m=1;m<500;m++){double aa=m*(b-m)*x/((a+2*m-1)*(a+2*m));d=1+aa*d;c=1+aa/c;d=1/d;h*=d*c;aa=-(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1));d=1+aa*d;c=1+aa/c;d=1/d;double e=d*c;h*=e;if(fabs(e-1)<1e-13)break;}return h;}
static double ib(double a,double b,double x){if(x<=0)return 0;if(x>=1)return 1;double t=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log(1-x));return x<(a+1)/(a+b+2)?t*bcf(a,b,x)/a:1-t*bcf(b,a,1-x)/b;}
static double pF(double f,double d1,double d2){return f<=0?1:ib(d2/2,d1/2,d2/(d2+d1*f));}
static int E,B,K[ME];static double C[MB][ME];
typedef struct{double Q,mz;double tr;}S; // tr: DL denominator part under consistency
static double yy[ME][64],vv[ME][64];
static S fit(double(*Y)[64],double t2){S o;double y[ME],V[ME],s2[ME],s1[ME];static double L[MB][MB],M[MB][ME];double z[MB];
 for(int e=0;e<E;e++){double a=0,b=0,c=0;for(int k=0;k<K[e];k++){double w=1/(vv[e][k]+t2);a+=w;b+=w*Y[e][k];c+=w*w;}y[e]=b/a;V[e]=1/a;s1[e]=a;s2[e]=c;}
 o.Q=0;for(int i=0;i<B;i++){for(int j=0;j<=i;j++){double a=0;for(int e=0;e<E;e++)a+=C[i][e]*V[e]*C[j][e];for(int k=0;k<j;k++)a-=L[i][k]*L[j][k];L[i][j]=i==j?sqrt(a):a/L[j][j];}
  double a=0;for(int e=0;e<E;e++){double m=C[i][e];a+=m*y[e];for(int k=0;k<i;k++)m-=L[i][k]*M[k][e];M[i][e]=m/L[i][i];}
  for(int k=0;k<i;k++)a-=L[i][k]*z[k];z[i]=a/L[i][i];o.Q+=z[i]*z[i];}
 o.mz=0;o.tr=0;for(int e=0;e<E;e++){double n=0,d=0;for(int i=0;i<B;i++){n+=M[i][e]*z[i];d+=M[i][e]*M[i][e];}o.tr+=s1[e]-s2[e]*(V[e]-V[e]*V[e]*d);if(d>1e-9){double q=fabs(n)/sqrt(d);if(q>o.mz)o.mz=q;}}
 return o;}
static int dfw;static double Cw;
static double Qwf(double(*Y)[64],double t2){double q=0;for(int e=0;e<E;e++){double a=0,b=0;for(int k=0;k<K[e];k++){double w=1/(vv[e][k]+t2);a+=w;b+=w*Y[e][k];}b/=a;for(int k=0;k<K[e];k++)q+=(Y[e][k]-b)*(Y[e][k]-b)/(vv[e][k]+t2);}return q;}
static double DL(double(*Y)[64]){double t=(Qwf(Y,0)-dfw)/Cw;return t>0?t:0;}
static double REML(double(*Y)[64],double t){ for(int it=0;it<200;it++){double g=0,h=0;for(int e=0;e<E;e++){double a=0,b=0,c=0,d=0;for(int k=0;k<K[e];k++){double w=1/(vv[e][k]+t);a+=w;b+=w*Y[e][k];c+=w*w;d+=w*w*w;}b/=a;for(int k=0;k<K[e];k++){double w=1/(vv[e][k]+t),r=Y[e][k]-b;g+=w*w*r*r;}g-=a-c/a;h+=c-2*d/a+c*c/a/a;}
   double n=t+g/h;if(n<0)n=0;if(fabs(n-t)<1e-9)return n;t=n;}return t;}
static double re(int ds){if(ds==1){double a=N(),b=N(),c=N(),d=N();return a/sqrt((b*b+c*c+d*d)/3)/sqrt(3);}if(ds==2)return -log(U())-1;return N();}
#define NO 14
int main(int c,char**v){int L,m;double tau,shift[ME],om,slo,shi;int R,Rb,nb,ds;unsigned long sd;
 // E B m | K | C | shift | tau om slo shi dist R Rb nb seed
 while(scanf("%d %d %d",&E,&B,&m)==3){for(int e=0;e<E;e++)if(!scanf("%d",K+e))return 1;for(int b=0;b<B;b++)for(int e=0;e<E;e++)if(!scanf("%lf",&C[b][e]))return 1;for(int e=0;e<E;e++)if(!scanf("%lf",shift+e))return 1;
  if(scanf("%lf %lf %lf %lf %d %d %d %d %lu",&tau,&om,&slo,&shi,&ds,&R,&Rb,&nb,&sd)!=9)return 1;seed(sd);
  float*out=malloc(sizeof(float)*NO*R);dfw=0;for(int e=0;e<E;e++)dfw+=K[e]-1;
  for(int r=0;r<R;r++){Cw=0;for(int e=0;e<E;e++){double mu=shift[e]+(om>0?om*N():0),a=0,b=0;for(int k=0;k<K[e];k++){double se=slo+(shi-slo)*U();vv[e][k]=se*se;yy[e][k]=mu+(tau>0?tau*re(ds):0)+se*N();a+=1/(se*se);b+=1/(se*se)/(se*se);}Cw+=a-b/a;}
   double Q0=Qwf(yy,0),t=DL(yy),tr=REML(yy,t);S f0=fit(yy,0),f=fit(yy,t),fr=fit(yy,tr);
   double tc=(Q0+f0.Q-dfw-B)/f0.tr;if(tc<0)tc=0;S fc=fit(yy,tc);
   double s2=Qwf(yy,t)/dfw,sm=s2>1?s2:1;double s2r=Qwf(yy,tr)/dfw;
   float*o=out+NO*r;o[0]=pchi(f.Q,B);o[1]=pchi(fr.Q,B);o[2]=pchi(fc.Q,B);o[3]=pF(f.Q/B/s2,B,dfw);o[4]=pF(f.Q/B/sm,B,dfw);o[5]=pF(f0.Q/B/(Q0/dfw),B,dfw);
   o[7]=erfc(f.mz/sqrt(2));double p=o[7]*m;o[8]=p>1?1:p;double tt=f.mz*f.mz/sm;p=pF(tt,1,dfw)*m;o[9]=p>1?1:p;o[6]=o[10]=2;
   o[11]=pF(fr.Q/B/s2r,B,dfw);p=erfc(fc.mz/sqrt(2))*m;o[12]=p>1?1:p;o[13]=erfc(fc.mz/sqrt(2));
   if(c>1&&r==0)fprintf(stderr,"tDL %.10g tREML %.10g tcons %.10g Q %.10g Qreml %.10g Qcons %.10g s2 %.8g dfw %d p %g %g %g\n",t,tr,tc,f.Q,fr.Q,fc.Q,s2,dfw,o[3],o[4],o[5]);
   if(c>1&&r==0){fprintf(stderr,"DATA");for(int e=0;e<E;e++)for(int k=0;k<K[e];k++)fprintf(stderr," %d %.15g %.15g",e,yy[e][k],sqrt(vv[e][k]));fprintf(stderr,"\n");}
   if(r<Rb){static double Y[ME][64];int a=0,b=0;for(int i=0;i<nb;i++){for(int e=0;e<E;e++)for(int k=0;k<K[e];k++)Y[e][k]=sqrt(vv[e][k]+t)*N();S q=fit(Y,DL(Y));a+=q.Q>=f.Q;b+=q.mz>=f.mz;}o[6]=(a+1.)/(nb+1);o[10]=(b+1.)/(nb+1);}
  }fwrite(out,sizeof(float),(size_t)NO*R,stdout);fflush(stdout);free(out);}}
