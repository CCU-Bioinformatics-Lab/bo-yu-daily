// SMC evidence for clone trees. usage: smc input NP NMOVE alpha beta seed usepairs
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#define NG 513
#define KM 6
#define EN 4
#define MAXS 3000
static int ng1,ng2; static double g1[64],w1[64],g2[64],w2[64];
static double en[EN],ew[EN],eRm;
static int nu; static float *T; static float cnt[MAXS]; // T[grid][u]
static int np; static float pc[4][MAXS], *R1,*R2; // [pair][e][grid]
static int K,par[KM],rel[KM][KM]; static double A0,B0; static int UP;
static uint64_t S[2];
static inline uint64_t nx(){uint64_t a=S[0],b=S[1];S[0]=b;a^=a<<23;S[1]=a^b^(a>>17)^(b>>26);return S[1]+b;}
static inline double U(){return ((nx()>>11)+0.5)/9007199254740992.0;}
static double G(){return sqrt(-2*log(U()))*cos(2*M_PI*U());}
static double gam(double a){if(a<1){double u=U();return gam(a+1)*pow(u,1/a);}double d=a-1./3,c=1/sqrt(9*d);for(;;){double x=G(),v=1+c*x;if(v<=0)continue;v=v*v*v;if(log(U())<.5*x*x+d-d*v+d*log(v))return d*v;}}
static double lb(int k,int n,double p){ if(p<=0)return k?-1e9:0; if(p>=1)return k==n?0:-1e9; return k*log(p)+(n-k)*log1p(-p);}
static double lch(int n,int k){return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1);}
static double fg(int i){double s=sin(i*M_PI/2/(NG-1));return s*s;}
static double trunc_(int n,double f){double q=0;for(int i=0;i<ng1;i++)for(int j=0;j<ng2;j++)q+=w1[i]*w2[j]*exp(n*log1p(-fmin(1-1e-12,f*(1-g1[i])+(1-f)*g2[j])));double r=1-q;return r<1e-9?1e-9:r;}
static void frac(const double*x,double*u,double*w,double*f){double s=0,t=0;for(int i=0;i<K;i++){u[i]=exp(x[i]);w[i]=exp(x[K+i]);s+=u[i];t+=w[i];}
 for(int i=0;i<K;i++){u[i]/=s;w[i]/=t;f[i]=u[i];} for(int i=K-1;i>0;i--)f[par[i]]+=f[i]; f[0]=1;}
static double lprior(const double*x){double l=0;for(int i=0;i<K;i++)l+=A0*x[i]-exp(x[i])+B0*x[K+i]-exp(x[K+i]);return l;}
static float buf[MAXS],pb[MAXS],tb[MAXS];
static double loglik(const double*x){
 double u[KM],w[KM],f[KM];frac(x,u,w,f);int gi[KM];float gf[KM];
 for(int k=0;k<K;k++){double z=asin(sqrt(fmin(1,f[k])))*2/M_PI*(NG-1);gi[k]=(int)z;if(gi[k]>NG-2)gi[k]=NG-2;gf[k]=z-gi[k];}
 for(int i=0;i<nu;i++)buf[i]=1e-30f;
 for(int k=0;k<K;k++){float*a=T+gi[k]*nu,*b=a+nu,c0=w[k]*(1-gf[k]),c1=w[k]*gf[k];for(int i=0;i<nu;i++)buf[i]+=c0*a[i]+c1*b[i];}
 float L=0;for(int i=0;i<nu;i++)L+=cnt[i]*logf(buf[i]); double tot=L;
 if(np&&UP){
  static float r1[KM][EN][MAXS],r2[KM][EN][MAXS];
  for(int k=0;k<K;k++)for(int e=0;e<EN;e++){float*a=R1+((size_t)gi[k]*EN+e)*np,*b=a+EN*np,c0=w[k]*ew[e]*(1-gf[k]),c1=w[k]*ew[e]*gf[k];for(int i=0;i<np;i++)r1[k][e][i]=c0*a[i]+c1*b[i];
   a=R2+((size_t)gi[k]*EN+e)*np;b=a+EN*np;for(int i=0;i<np;i++)r2[k][e][i]=c0*a[i]+c1*b[i];}
  for(int i=0;i<np;i++)pb[i]=1e-35f;
  for(int c=0;c<K;c++)for(int d=0;d<K;d++){double q11,q10,q01,q00;
   if(c==d){q11=f[c];q10=q01=0;}else if(rel[c][d]==1){q11=f[d];q10=f[c]-f[d];q01=0;}else if(rel[c][d]==2){q11=f[c];q01=f[d]-f[c];q10=0;}else{q11=0;q10=f[c];q01=f[d];}
   q00=1-q11-q10-q01;if(q00<0)q00=0;if(q10<0)q10=0;if(q01<0)q01=0;
   for(int e=0;e<EN;e++)for(int h=0;h<EN;h++){double a=1-en[e],b=1-en[h],z=eRm;
    double p11=q11*a*b+q10*a*z+q01*z*b+q00*z*z, pa=(q11+q10)*a+(q01+q00)*z, pbb=(q11+q01)*b+(q10+q00)*z;
    float l1=log(p11+1e-12),l2=log(fmax(pa-p11,1e-12)),l3=log(fmax(pbb-p11,1e-12)),l4=log(fmax(1-pa-pbb+p11,1e-12));
    float*x1=r1[c][e],*x2=r2[d][h];
    for(int i=0;i<np;i++)pb[i]+=expf(l1*pc[0][i]+l2*pc[1][i]+l3*pc[2][i]+l4*pc[3][i])*x1[i]*x2[i];
   }}
  float M=0;for(int i=0;i<np;i++)M+=logf(pb[i]);tot+=M;
 }
 return tot;}
static int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
int main(int ac,char**av){
 FILE*F=fopen(av[1],"r");int NP=atoi(av[2]),NM=atoi(av[3]);A0=atof(av[4]);B0=atof(av[5]);S[0]=atoi(av[6])*7919+12345;S[1]=S[0]*6364136223846793005ULL+1;UP=atoi(av[7]);for(int i=0;i<50;i++)nx();
 fscanf(F,"%d",&ng1);for(int i=0;i<ng1;i++)fscanf(F,"%lf%lf",g1+i,w1+i);fscanf(F,"%d",&ng2);for(int i=0;i<ng2;i++)fscanf(F,"%lf%lf",g2+i,w2+i);
 for(int i=0;i<EN;i++)fscanf(F,"%lf%lf",en+i,ew+i);fscanf(F,"%lf",&eRm);
 static double tr[400][NG];for(int n=1;n<400;n++)for(int g=0;g<NG;g++)tr[n][g]=trunc_(n,fg(g));
 fscanf(F,"%d",&nu);T=malloc(sizeof(float)*NG*nu);
 for(int i=0;i<nu;i++){int a,n;float c;fscanf(F,"%d%d%f",&a,&n,&c);cnt[i]=c;double lc=lch(n,a);
  for(int g=0;g<NG;g++){double f=fg(g),s=0;for(int p=0;p<ng1;p++)for(int q=0;q<ng2;q++)s+=w1[p]*w2[q]*exp(lc+lb(a,n,f*(1-g1[p])+(1-f)*g2[q]));T[g*nu+i]=s/tr[n][g];}}
 fscanf(F,"%d",&np);R1=malloc(sizeof(float)*NG*EN*(np+1));R2=malloc(sizeof(float)*NG*EN*(np+1));
 for(int i=0;i<np;i++){int a[2],n[2];fscanf(F,"%f%f%f%f%d%d%d%d",&pc[0][i],&pc[1][i],&pc[2][i],&pc[3][i],a,n,a+1,n+1);
  int m=pc[0][i]+pc[1][i]+pc[2][i]+pc[3][i],r[2]={a[0]-(int)(pc[0][i]+pc[1][i]),a[1]-(int)(pc[0][i]+pc[2][i])};
  for(int s=0;s<2;s++)for(int g=0;g<NG;g++)for(int e=0;e<EN;e++){double f=fg(g);(s?R2:R1)[((size_t)g*EN+e)*np+i]=exp(lch(n[s]-m,r[s])+lb(r[s],n[s]-m,f*(1-en[e])+(1-f)*eRm)+m*0.15)/tr[n[s]][g];}}
 int nt;fscanf(F,"%d",&nt);
 for(int t=0;t<nt;t++){double pt;fscanf(F,"%d%lf",&K,&pt);for(int i=0;i<K;i++)fscanf(F,"%d",par+i);
  for(int i=0;i<K;i++)for(int j=0;j<K;j++){rel[i][j]=0;int z=j;while(z>0){z=par[z];if(z==i&&i!=j)rel[i][j]=1;}z=i;while(z>0){z=par[z];if(z==j&&i!=j)rel[i][j]=2;}}
  int D=2*K;
  if(K==1){double x[2]={0,0};printf("1 %g %.3f 0 1.000:1.000\n",pt,loglik(x));fflush(stdout);continue;}
  double*X=malloc(sizeof(double)*NP*D),*Y=malloc(sizeof(double)*NP*D),*l=malloc(8*NP),*l2=malloc(8*NP),*W=malloc(8*NP);
  for(int i=0;i<NP;i++){for(int d=0;d<D;d++){double z=gam(d<K?A0:B0);X[i*D+d]=log(z+1e-300);}l[i]=loglik(X+i*D);}
  double beta=0,Z=0,sc=0.6;int it=0;
  while(beta<1){it++;
   double mx=-1e300;for(int i=0;i<NP;i++)if(l[i]>mx)mx=l[i];
   double lo=0,hi=1-beta;
   for(int q=0;q<50;q++){double d=q?0.5*(lo+hi):hi,s=0,s2=0;for(int i=0;i<NP;i++){double w=exp(d*(l[i]-mx));s+=w;s2+=w*w;}if(s*s/s2>=0.5*NP){lo=d;if(!q)break;}else hi=d;}
   double d=lo;if(d<1e-12)d=1e-12;double s=0;for(int i=0;i<NP;i++){W[i]=exp(d*(l[i]-mx));s+=W[i];}
   Z+=log(s/NP)+d*mx;beta+=d;if(beta>1-1e-9)beta=1;
   double c=0,u=U();int j=0;c=W[0]/s*NP;for(int i=0;i<NP;i++){while(c<i+u&&j<NP-1){j++;c+=W[j]/s*NP;}memcpy(Y+i*D,X+j*D,8*D);l2[i]=l[j];}
   double*tp=X;X=Y;Y=tp;tp=l;l=l2;l2=tp;
   // moves: DE moves (difference of two particles) + swap + single-coordinate
   int mv=beta==1?NM*2:NM;
   for(int m=0;m<mv;m++){int acc=0,tot=0;
    for(int i=0;i<NP;i++){double y[2*KM],*x=X+i*D;memcpy(y,x,8*D);double ty=U();int de=0;double lj=0;
     if(ty<0.75){de=1;int a=nx()%NP,b=nx()%NP;double g=sc*(0.5+U());if(U()<.1)g*=.2;int part=U()*3;for(int k=0;k<D;k++)if(part==0||(part==1&&k<K)||(part==2&&(U()<.5)))y[k]+=g*(X[a*D+k]-X[b*D+k])+1e-3*G();}
     else if(ty<0.9){int k=nx()%D;y[k]+=G()*(U()<.5?.3:1.5);}
     else {int a=1+nx()%(K-1),b=nx()%K;if(a!=b){double z=y[K+a];y[K+a]=y[K+b];y[K+b]=z;if(U()<.5){z=y[a];y[a]=y[b];y[b]=z;}}}
     double L=loglik(y),r=beta*(L-l[i])+lprior(y)-lprior(x)+lj;int ok=log(U())<r;if(de){tot++;acc+=ok;}
     if(ok){memcpy(x,y,8*D);l[i]=L;}}
    double ar=(double)acc/(tot+1);sc*=exp(0.7*(ar-0.25));if(sc>2)sc=2;if(sc<.02)sc=.02;}
  }
  int b=0;double ml=0;for(int i=0;i<NP;i++){ml+=l[i]/NP;if(l[i]>l[b])b=i;}
  double u[KM],w[KM],f[KM];frac(X+b*D,u,w,f);
  // posterior mean of sum log u, sum log w stored for prior reweighting
  printf("%d %g %.3f %d",K,pt,Z,it);for(int k=0;k<K;k++)printf(" %.3f:%.3f",f[k],w[k]);printf(" |");for(int k=0;k<K;k++)printf(" %d",par[k]);printf(" | ml %.2f best %.2f",ml,l[b]);
  // reweight alpha/beta grid
  double al[5]={.5,.75,1,1.5,2};for(int q=0;q<2;q++)for(int z=0;z<5;z++){double da=al[z]-(q?B0:A0),c0=q?B0:A0,m=-1e300,s=0;static double v[200000];for(int i=0;i<NP;i++){frac(X+i*D,u,w,f);double r=0;for(int k=0;k<K;k++)r+=da*log((q?w[k]:u[k])+1e-300);v[i]=r;if(r>m)m=r;}for(int i=0;i<NP;i++)s+=exp(v[i]-m);
   printf(" %.3f",log(s/NP)+m+lgamma(K*al[z])-K*lgamma(al[z])-lgamma(K*c0)+K*lgamma(c0));}
  // joint posterior of (clones with >=5 SNVs, clones with >=1 SNV) by sampling assignments
  double H[KM+1][KM+1];memset(H,0,sizeof H);
  for(int i=0;i<NP;i++){const double*x=X+i*D;frac(x,u,w,f);int ct[KM]={0},gi[KM];for(int k=0;k<K;k++){gi[k]=(int)(asin(sqrt(fmin(1,f[k])))*2/M_PI*(NG-1)+.5);}
   for(int q=0;q<nu;q++){double c[KM],s=0;for(int k=0;k<K;k++)c[k]=(s+=w[k]*T[(size_t)gi[k]*nu+q]);for(int r=0;r<(int)cnt[q];r++){double z=U()*s;int k=0;while(k<K-1&&z>c[k])k++;ct[k]++;}}
   for(int q=0;q<2*np;q++){double z=U();int k=0;while(k<K-1&&z>w[k]){z-=w[k];k++;}ct[k]++;}
   int a=0,b=0;for(int k=0;k<K;k++){a+=ct[k]>=5;b+=ct[k]>0;}H[a][b]+=1.0/NP;}
  printf(" | H");for(int a=0;a<=K;a++)for(int b=a;b<=K;b++)if(H[a][b]>0)printf(" %d,%d,%.5f",a,b,H[a][b]);
  printf("\n");fflush(stdout);free(X);free(Y);free(l);free(l2);free(W);
 }
}
