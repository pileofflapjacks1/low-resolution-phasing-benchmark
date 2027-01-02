/* least-squares search: J = L - ka/2 V, R copies side by side. Blocked heat bath: each step redraws a random part of the phases from the field of the current state */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define R 16
typedef struct{uint32_t a[R],b[R],c[R],d[R];} rng_t;
static inline void u01(rng_t*g,float*restrict o){for(int r=0;r<R;r++){uint32_t t=g->d[r],s=g->a[r];g->d[r]=g->c[r];g->c[r]=g->b[r];g->b[r]=s;t^=t<<11;t^=t>>8;g->a[r]=t^s^(s>>19);o[r]=(float)(g->a[r]>>8)*5.9604645e-8f+2.9e-8f;}}
/* ne entries sorted by row; ix[3*e], sg[3*e]; K complex; nr rows; fam[row]; G,W,B per row; den per family */
void grad(int n,int ne,int nr,int nf,const int32_t*ix,const float*sg,const float*kr,const float*ki,const int64_t*rp,const int32_t*fam,const float*G,const float*W,const float*B,const float*iden,const float*X,const float*Y,float ka,float*restrict q,float*restrict fs,float*restrict HX,float*restrict HY,float*restrict Lo,float*restrict Vo){
  memset(fs,0,sizeof(float)*(size_t)nf*R); memset(HX,0,sizeof(float)*(size_t)n*R); memset(HY,0,sizeof(float)*(size_t)n*R); double L[R]={0},V[R]={0};
  for(int j=0;j<nr;j++){ float s[R]; for(int r=0;r<R;r++)s[r]=0;
    for(int64_t e=rp[j];e<rp[j+1];e++){ const float*ax=X+(size_t)ix[3*e]*R,*ay=Y+(size_t)ix[3*e]*R,*bx=X+(size_t)ix[3*e+1]*R,*by=Y+(size_t)ix[3*e+1]*R,*cx=X+(size_t)ix[3*e+2]*R,*cy=Y+(size_t)ix[3*e+2]*R; float sa=sg[3*e],sb=sg[3*e+1],sc=sg[3*e+2],k0=kr[e],k1=ki[e];
      #pragma GCC ivdep
      for(int r=0;r<R;r++){ float A=sa*ay[r],b=sb*by[r],c=sc*cy[r]; float re=bx[r]*cx[r]-b*c,im=bx[r]*c+b*cx[r]; float fr=k0*re-k1*im,fi=k0*im+k1*re; s[r]+=ax[r]*fr-A*fi; } }
    float w=W[j]*B[j]; float*F=fs+(size_t)fam[j]*R,*Q=q+(size_t)j*R; for(int r=0;r<R;r++){Q[r]=s[r];F[r]+=w*s[r];} }
  for(int f=0;f<nf;f++)for(int r=0;r<R;r++)fs[(size_t)f*R+r]*=iden[f];
  for(int j=0;j<nr;j++){ float d[R]; const float*F=fs+(size_t)fam[j]*R,*Q=q+(size_t)j*R; for(int r=0;r<R;r++){ float h=Q[r]-B[j]*F[r]; L[r]+=G[j]*Q[r]; V[r]+=W[j]*h*h; d[r]=G[j]-ka*W[j]*h; }
    for(int64_t e=rp[j];e<rp[j+1];e++){ size_t ia=(size_t)ix[3*e]*R,ib=(size_t)ix[3*e+1]*R,ic=(size_t)ix[3*e+2]*R; const float*ax=X+ia,*ay=Y+ia,*bx=X+ib,*by=Y+ib,*cx=X+ic,*cy=Y+ic; float*hax=HX+ia,*hay=HY+ia,*hbx=HX+ib,*hby=HY+ib,*hcx=HX+ic,*hcy=HY+ic; float sa=sg[3*e],sb=sg[3*e+1],sc=sg[3*e+2],k0=kr[e],k1=ki[e];
      #pragma GCC ivdep
      for(int r=0;r<R;r++){ float axr=ax[r],bxr=bx[r],cxr=cx[r],a=sa*ay[r],b=sb*by[r],c=sc*cy[r]; float kar=k0*d[r],kai=k1*d[r];
        float bcr=bxr*cxr-b*c,bci=bxr*c+b*cxr; float far=kar*bcr-kai*bci,fai=kar*bci+kai*bcr; hax[r]+=far; hay[r]-=sa*fai;
        float kr_=kar*axr-kai*a,ki_=kar*a+kai*axr; float fbr=kr_*cxr-ki_*c,fbi=kr_*c+ki_*cxr; hbx[r]+=fbr; hby[r]-=sb*fbi;
        float fcr=kr_*bxr-ki_*b,fci=kr_*b+ki_*bxr; hcx[r]+=fcr; hcy[r]-=sc*fci; } } }
  for(int r=0;r<R;r++){Lo[r]=L[r];Vo[r]=V[r];} }
void anneal(int n,int ne,int nr,int nf,const uint8_t*cen,const int32_t*ix,const float*sg,const float*kr,const float*ki,const int64_t*rp,const int32_t*fam,const float*G,const float*W,const float*B,const float*iden,const float*D,float*X,float*Y,float ka,int ns,const float*T,const float*fr,const float*tab,uint64_t seed,float*Lo,float*Vo){
  float*q=aligned_alloc(64,sizeof(float)*(size_t)nr*R),*fs=aligned_alloc(64,sizeof(float)*(size_t)nf*R),*HX=aligned_alloc(64,sizeof(float)*(size_t)n*R),*HY=aligned_alloc(64,sizeof(float)*(size_t)n*R);
  rng_t g; uint64_t z=seed*0x9E3779B97F4A7C15ull+12345; uint32_t*p=(uint32_t*)&g; for(int i=0;i<4*R;i++){z^=z>>12;z^=z<<25;z^=z>>27;p[i]=(uint32_t)((z*2685821657736338717ull)>>32)|1u;}
  float u[R],v[R],m0[R];
  for(int s=0;s<ns;s++){ grad(n,ne,nr,nf,ix,sg,kr,ki,rp,fam,G,W,B,iden,X,Y,ka,q,fs,HX,HY,Lo,Vo); float iT=1.f/T[s],f=fr[s];
    for(int i=0;i<n;i++){ float*x=X+(size_t)i*R,*y=Y+(size_t)i*R,*hx=HX+(size_t)i*R,*hy=HY+(size_t)i*R; u01(&g,m0); u01(&g,u); u01(&g,v); float kd=ka*D[i];
      if(cen[i]) for(int r=0;r<R;r++){ float e=2*(hx[r]+kd*x[r])*iT; e=e>40?40:(e<-40?-40:e); float nx=u[r]*(1+expf(-e))<1.f?1.f:-1.f; x[r]=m0[r]<f?nx:x[r]; y[r]=0; }
      else for(int r=0;r<R;r++){ float a=(hx[r]+kd*x[r])*iT,b=(hy[r]+kd*y[r])*iT,m=sqrtf(a*a+b*b),fm=m*4.f; fm=fm>159.f?159.f:fm; int im=(int)fm; float w=fm-im; float s2=m>=39.5f?m:tab[im]*(1-w)+tab[im+1]*w,sd=sqrtf(s2*-2.f*logf(u[r])),an=6.2831853f*v[r]; a+=sd*cosf(an); b+=sd*sinf(an); float k=1.f/sqrtf(a*a+b*b+1e-20f); int t=m0[r]<f; x[r]=t?a*k:x[r]; y[r]=t?b*k:y[r]; } } }
  grad(n,ne,nr,nf,ix,sg,kr,ki,rp,fam,G,W,B,iden,X,Y,ka,q,fs,HX,HY,Lo,Vo); free(q);free(fs);free(HX);free(HY); }
