/* Many copies of the phase search advanced side by side (R lanes). Heat-bath step with a projected-normal draw whose
   mean resultant matches von Mises at small and large field. Optional pull between copies (gamma). */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifndef R
#define R 32
#endif
typedef struct{uint32_t a[R],b[R],c[R],d[R];} rng_t;
static inline void u01(rng_t*g,float*restrict o){for(int r=0;r<R;r++){uint32_t t=g->d[r],s=g->a[r];g->d[r]=g->c[r];g->c[r]=g->b[r];g->b[r]=s;t^=t<<11;t^=t>>8;g->a[r]=t^s^(s>>19);o[r]=(float)(g->a[r]>>8)*5.9604645e-8f+2.9e-8f;}}
void sweep(int n,const uint8_t*cen,const int64_t*ptr,const int32_t*o1,const int32_t*o2,const float*s0,const float*s1,const float*s2,const float*wr,const float*wi,
           float*restrict X,float*restrict Y,int ns,const float*Tl /*ns*R*/,const float*gam,const float*tab,uint64_t seed,const float*ex,const float*ey,double*ax_,double*ay_,int burn){
  rng_t g; uint64_t q=seed*0x9E3779B97F4A7C15ull+12345; uint32_t*p=(uint32_t*)&g; for(int i=0;i<4*R;i++){q^=q>>12;q^=q<<25;q^=q>>27;p[i]=(uint32_t)((q*2685821657736338717ull)>>32)|1u;}
  int*perm=malloc(n*sizeof(int)); for(int i=0;i<n;i++)perm[i]=i; float hx[R],hy[R],u[R],v[R];
  for(int s=0;s<ns;s++){ const float*T=Tl+(size_t)s*R; float ga=gam[s];
    for(int i=n-1;i>0;i--){q^=q>>12;q^=q<<25;q^=q>>27; int j=(int)(((q*2685821657736338717ull)>>32)%(uint64_t)(i+1)); int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    for(int ii=0;ii<n;ii++){ int i=perm[ii]; if(cen[i]==2) continue; for(int r=0;r<R;r++){hx[r]=ex[(size_t)i*R+r];hy[r]=ey[(size_t)i*R+r];}
      for(int64_t k=ptr[i];k<ptr[i+1];k++){ const float*ax=X+(size_t)o1[k]*R,*ay=Y+(size_t)o1[k]*R,*bx=X+(size_t)o2[k]*R,*by=Y+(size_t)o2[k]*R; float a=s1[k],b=s2[k],ab=a*b,w0=wr[k],w1=wi[k],w0s=w0*s0[k],w1s=w1*s0[k];
        #pragma GCC ivdep
        for(int r=0;r<R;r++){ float re=ax[r]*bx[r]-ab*ay[r]*by[r],im=b*ax[r]*by[r]+a*ay[r]*bx[r]; hx[r]+=w0*re-w1*im; hy[r]-=w0s*im+w1s*re; } }
      float*x=X+(size_t)i*R,*y=Y+(size_t)i*R;
      if(ga!=0.f){float mx=0,my=0; for(int r=0;r<R;r++){mx+=x[r];my+=y[r];} for(int r=0;r<R;r++){hx[r]+=ga*(mx-x[r]);hy[r]+=ga*(my-y[r]);}}
      u01(&g,u);
      if(cen[i]){ for(int r=0;r<R;r++){float e=2*hx[r]/T[r]; e=e>40?40:(e<-40?-40:e); x[r]=u[r]*(1+expf(-e))<1.f?1.f:-1.f; y[r]=0;} }
      else{ u01(&g,v);
        for(int r=0;r<R;r++){ float a=hx[r]/T[r],b=hy[r]/T[r],m=sqrtf(a*a+b*b),fm=m*4.f; int im=(int)fm; im=im>159?159:im; float fr=fm-im; float s2=m>=40.f?m:tab[im]*(1-fr)+tab[im+1]*fr, sd=sqrtf(s2*-2.f*logf(u[r])),an=6.2831853f*v[r]; a+=sd*cosf(an); b+=sd*sinf(an); float z=1.f/sqrtf(a*a+b*b+1e-20f); x[r]=a*z; y[r]=b*z; } } }  if(s>=burn) for(int i=0;i<n;i++){double a=0,b=0; for(int r=0;r<R;r++){a+=X[(size_t)i*R+r];b+=Y[(size_t)i*R+r];} ax_[i]+=a; ay_[i]+=b;} }
  free(perm); }
void energy(int n,const int64_t*ptr,const int32_t*o1,const int32_t*o2,const float*s0,const float*s1,const float*s2,const float*wr,const float*wi,const float*X,const float*Y,double*out){
  double acc[R]; for(int r=0;r<R;r++)acc[r]=0;
  for(int i=0;i<n;i++){ float hx[R],hy[R]; for(int r=0;r<R;r++)hx[r]=hy[r]=0.f;
    for(int64_t k=ptr[i];k<ptr[i+1];k++){ const float*ax=X+(size_t)o1[k]*R,*ay=Y+(size_t)o1[k]*R,*bx=X+(size_t)o2[k]*R,*by=Y+(size_t)o2[k]*R; float a=s1[k],b=s2[k],ab=a*b,w0=wr[k],w1=wi[k],w0s=w0*s0[k],w1s=w1*s0[k];
      for(int r=0;r<R;r++){ float re=ax[r]*bx[r]-ab*ay[r]*by[r],im=b*ax[r]*by[r]+a*ay[r]*bx[r]; hx[r]+=w0*re-w1*im; hy[r]-=w0s*im+w1s*re; } }
    const float*x=X+(size_t)i*R,*y=Y+(size_t)i*R; for(int r=0;r<R;r++)acc[r]+=hx[r]*x[r]+hy[r]*y[r]; }
  for(int r=0;r<R;r++)out[r]=acc[r]/3.0; }
