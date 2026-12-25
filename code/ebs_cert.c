/* ebs_cert.c: interval certificate for unstable radial modes of the
 * one-node (first excited) mini-boson star family.
 *
 * Everything runs with the SSE2 rounding mode "toward +infinity".  An interval
 * [l,h] is stored as (n,h) with n=-l, so one rounding mode gives both ends.
 * No libm, no hardware square root, no x87, no fused multiply-add.
 * Quantities computed in plain double ("float hints") are never trusted: they
 * only choose centres, bases and trial functions that are then checked.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef N
#define N 18            /* Taylor order: u = sum_{k<N} u_k t^k + R t^N       */
#endif
#define ND 12           /* dynamic states                                    */
#define NP 4            /* parameters eps, G, SR, SI                         */
#define NC (1+ND+NP)    /* value + gradient columns                          */
#define NBM 6          /* break points for the growing mode (at most)       */
#define NU (5+12*NBM)    /* unknowns: G, SR, SI, bR, bI, eta_1, ..., eta_NBM  */
#define NZ (1+NU)       /* generators: eps and the unknowns                  */
#define KP 24           /* number of coefficients of a tail trial function   */

/* ---------- control register ------------------------------------------- */
static void set_mxcsr(unsigned v){ __asm__ __volatile__("ldmxcsr %0"::"m"(v)); }
static unsigned get_mxcsr(void){ unsigned v; __asm__ __volatile__("stmxcsr %0":"=m"(v)); return v; }
#define MX_UP 0x5F80u   /* round up, all exceptions masked, flags cleared    */
#define MX_BAD 0x000Du  /* invalid | divide by zero | overflow sticky flags  */

/* ---------- intervals --------------------------------------------------- */
typedef struct { double n, h; } iv;
static inline double dmax(double a,double b){ return a>b?a:b; }
static inline double dabs(double a){ return a<0?-a:a; }
static inline iv I(double x){ iv r; r.n=-x; r.h=x; return r; }
static inline iv I2(double l,double h){ iv r; r.n=-l; r.h=h; return r; }
static inline iv add(iv a,iv b){ iv r; r.n=a.n+b.n; r.h=a.h+b.h; return r; }
static inline iv neg(iv a){ iv r; r.n=a.h; r.h=a.n; return r; }
static inline iv sub(iv a,iv b){ iv r; r.n=a.n+b.h; r.h=a.h+b.n; return r; }
static inline iv mul(iv a,iv b){
  iv r; double an=-a.n, ah=-a.h;
  r.h=dmax(dmax(a.n*b.n,a.h*b.h),dmax(an*b.h,ah*b.n));
  r.n=dmax(dmax(a.n*b.h,a.h*b.n),dmax(an*b.n,ah*b.h));
  return r; }
static inline iv muld(iv a,double d){ return mul(a,I(d)); }
static inline iv hull(iv a,iv b){ iv r; r.n=dmax(a.n,b.n); r.h=dmax(a.h,b.h); return r; }
static inline double mag(iv a){ return dmax(a.n,a.h); }
static inline double mid(iv a){ return 0.5*(a.h-a.n); }
static inline double lo(iv a){ return -a.n; }
static inline iv pm(double r){ iv x; x.n=r; x.h=r; return x; }
static int fail_flag=0;
static const char *fail_msg="";
static void fail(const char*m){ if(!fail_flag){ fail_flag=1; fail_msg=m; } }
static iv inv(iv a){                      /* 0 must not lie in a             */
  iv r; if(!(a.n<0.0) && !(a.h<0.0)){ fail("division"); return I(0); }
  /* 1/[l,h]=[1/h,1/l];  -(1/h) rounded up = (-1)/h rounded up               */
  r.n=(-1.0)/a.h; r.h=1.0/(-a.n); return r; }
static iv sqr(iv a){ iv r=mul(a,a); if(r.n>0) r.n=0; return r; }
static double usqrt(double x){            /* rigorous upper bound of sqrt    */
  double s; int i; if(!(x>0)) { if(x==0) return 0; fail("sqrt"); return 0; }
  s=x>1?x:1; for(i=0;i<1100;i++){ double t=0.5*(s+x/s); if(!(t<s)) break; s=t; }
  s=s*(1.0+0x1p-50);
  /* check  -(s*s) rounded up  <= -x , hence s*s >= x exactly                */
  if(!((-s)*s<=-x)) fail("sqrt check");
  return s; }

/* ---------- complex helpers ---------------------------------------------- */
typedef struct { iv r,i; } ci;
static double cmag(ci a){ double x=mag(a.r),y=mag(a.i); return usqrt(x*x+y*y); }

/* ======================================================================
 * Tape: the vector field as a list of real operations, evaluated order by
 * order in t with values and gradients.
 * ====================================================================== */
enum { OST, OCON, OX, OXI, OMUL, OADD, OSUB, OSC, OZERO };
#define MAXT 420
typedef struct {
  int op,a,b,c0;            /* c0: constant in t                         */
  double s;
  unsigned mask;            /* nonzero gradient columns                  */
  iv c[N][NC], P[NC], OV[NC], R[NC];
} node;
static node T[MAXT]; static int nt;
static int rhs[ND];          /* smooth part of the right-hand side           */
static int lin[ND];          /* multiplicity m of the term -m y/x            */
static int Nst[ND],Npar[NP];
static int nx,nxi;
static int nw2,niw2;   /* constants needing special evaluation         */
static int nis[2];
static int ns0;              /* first node after the states/constants        */

static int nw(int op,int a,int b,double s){
  node*q=&T[nt]; q->op=op;q->a=a;q->b=b;q->s=s;
  q->mask=0; q->c0=0;
  if(op==OMUL||op==OADD||op==OSUB){ q->mask=T[a].mask|T[b].mask; q->c0=T[a].c0&&T[b].c0; }
  if(op==OSC){ q->mask=T[a].mask; q->c0=T[a].c0; }
  if(nt>=MAXT-1){ fprintf(stderr,"tape\n"); exit(2); }
  return nt++; }
static int M(int a,int b){ return nw(OMUL,a,b,0); }
static int Ad(int a,int b){ return nw(OADD,a,b,0); }
static int Su(int a,int b){ return nw(OSUB,a,b,0); }
static int Sc(int a,double s){ return nw(OSC,a,0,s); }
typedef struct { int r,i; } cn;
static cn cN(int r,int i){ cn z; z.r=r; z.i=i; return z; }
static cn cM(cn a,cn b){ return cN(Su(M(a.r,b.r),M(a.i,b.i)),Ad(M(a.r,b.i),M(a.i,b.r))); }
static cn rM(int a,cn b){ return cN(M(a,b.r),M(a,b.i)); }
static cn cA(cn a,cn b){ return cN(Ad(a.r,b.r),Ad(a.i,b.i)); }
static cn cS(cn a,cn b){ return cN(Su(a.r,b.r),Su(a.i,b.i)); }
static cn cC(cn a,double s){ return cN(Sc(a.r,s),Sc(a.i,s)); }
static cn cJ(cn a,double s){ return cN(Sc(a.i,-s),Sc(a.r,s)); }     /* i s a */
static int con(unsigned mask){ int n=nw(OCON,0,0,0); T[n].mask=mask; T[n].c0=1; return n; }

/* states: 0 b=a/x, 1 c, 2 f, 3 g, 4,5 u+, 6,7 p+, 8,9 u-, 10,11 p-, where
 * u+- = alpha +- i beta, p+- = alpha' +- i gamma,
 * a=x b, A=1+eps a, C=1-eps c.                                              */
static void build(void){
  int i; nt=0;
  for(i=0;i<ND;i++){ Nst[i]=nw(OST,i,0,0); T[Nst[i]].mask=1u<<(1+i); }
  for(i=0;i<4;i++) T[Nst[i]].mask=(0xFu<<1)|(3u<<(1+ND));
  for(i=4;i<ND;i++) T[Nst[i]].mask=((1u<<NC)-1)&~1u;
  for(i=0;i<NP;i++) Npar[i]=con(1u<<(1+ND+i));
  int one=con(0), two=con(0); T[one].s=1; T[two].s=2;
  nw2=con(3u<<(1+ND)); niw2=con(3u<<(1+ND));
  nis[0]=con(12u<<(1+ND)); nis[1]=con(12u<<(1+ND));
  nx=nw(OX,0,0,0); nxi=nw(OXI,0,0,0);
  int eps=Npar[0],G=Npar[1]; cn S=cN(Npar[2],Npar[3]);
  ns0=nxi+1;
  cn iS=cN(nis[0],nis[1]);
  cn wS=rM(nw2,iS), h2=cC(wS,0.5), eS=rM(eps,cM(S,rM(niw2,S)));
  int b=Nst[0],c=Nst[1],f=Nst[2],g=Nst[3];
  cn up=cN(Nst[4],Nst[5]),pp=cN(Nst[6],Nst[7]),um=cN(Nst[8],Nst[9]),pm_=cN(Nst[10],Nst[11]);
  cn al=cC(cA(up,um),0.5),ap=cC(cA(pp,pm_),0.5),be=cJ(cS(up,um),-0.5),ga=cJ(cS(pp,pm_),-0.5);
  int x=nx;
  int A=Ad(one,M(eps,M(x,b))), C=Su(one,M(eps,c)), AC=M(A,C);
  int k=Su(G,M(nw2,c)), ek=M(eps,k), Ak=M(A,k), tk=Ad(two,ek);
  int f2=M(f,f), Af2=M(A,f2), T1=M(x,Af2), eg2=M(eps,M(g,g)), xg=M(x,g);
  int P2=M(eps,Su(b,T1));
  rhs[0]=Su(M(A,Ad(M(tk,Af2),eg2)),M(eps,M(b,b)));                 lin[0]=2;
  rhs[1]=M(C,Ad(b,M(x,Ad(M(ek,Af2),eg2))));                        lin[1]=0;
  rhs[2]=Ad(g,Sc(g,0));                                            lin[2]=0;
  rhs[3]=Sc(Ad(M(P2,g),M(Ak,f)),-1);                               lin[3]=2;
  cn Lx=cC(cA(rM(eps,rM(g,al)),cM(wS,cS(rM(g,be),rM(f,ga)))),2);
  cn L=rM(x,Lx), ALx=rM(A,Lx), Sb=cM(S,be);
  int xAf=M(x,M(A,f)); cn T1L=rM(T1,L);
  cn np=cA(ALx,rM(eps,cA(rM(k,rM(eps,T1L)),
        cC(cA(rM(xAf,cS(rM(k,al),rM(C,Sb))),rM(xg,ap)),2))));
  cn nml=cS(cC(cS(ALx,rM(eps,T1L)),2),cC(rM(xAf,al),4));
  int ef=M(eps,f), eg=M(eps,g);
  cn hn=cM(h2,np), fh=cJ(rM(f,hn),1);
  cn k2=cC(cA(rM(M(ef,Ak),L),cC(rM(eg,nml),0.5)),-1);
  cn b2=cJ(cS(rM(g,hn),cC(rM(M(ef,AC),cM(S,L)),0.5)),1), S2=cJ(S,2);
  cn e1=cA(pp,fh), e2=cS(pm_,fh);
  rhs[4]=e1.r; rhs[5]=e1.i; lin[4]=lin[5]=0;
  rhs[8]=e2.r; rhs[9]=e2.i; lin[8]=lin[9]=0;
  cn kp=rM(AC,cS(eS,S2)), km=rM(AC,cA(eS,S2));   /* AC(eps S^2/w^2 -+ 2 i S) */
  kp.r=Su(kp.r,Ak); km.r=Su(km.r,Ak);
  cn d=cA(cS(cM(kp,up),rM(P2,pp)),cA(k2,b2));
  cn q=cA(cS(cM(km,um),rM(P2,pm_)),cS(k2,b2));
  rhs[6]=d.r; rhs[7]=d.i; lin[6]=lin[7]=2;
  rhs[10]=q.r; rhs[11]=q.i; lin[10]=lin[11]=2;
}
#define FORC(q,m) for(q=0;q<NC;q++) if(q==0||((m)>>q&1u))

static int grad_on;            /* 0: values only                              */
static iv hstep, xstart; static int singular;
static unsigned gm(unsigned m){ return grad_on?m:0; }

static void set_consts(const iv y[ND],const iv p[NP]){
  int i,k;
  for(i=0;i<nt;i++) if(T[i].op==OST||T[i].op==OCON||T[i].op==OX||T[i].op==OXI)
    { memset(T[i].c,0,sizeof T[i].c); memset(T[i].R,0,sizeof T[i].R); }
  for(i=0;i<ND;i++){ T[Nst[i]].c[0][0]=y[i];
    if(!singular||(i>=4&&!(i&2))) T[Nst[i]].c[0][1+i]=I(1); }
  for(i=0;i<NP;i++){ T[Npar[i]].c[0][0]=p[i]; T[Npar[i]].c[0][1+ND+i]=I(1); }
  T[Npar[NP-1]+1].c[0][0]=I(1); T[Npar[NP-1]+2].c[0][0]=I(2);
  int ce=1+ND,cg=ce+1,cr=ce+2,cim=ce+3;
  iv w2=add(I(1),mul(p[0],p[1])), iw=inv(w2), miw2=neg(sqr(iw));
  T[nw2].c[0][0]=w2; T[nw2].c[0][ce]=p[1]; T[nw2].c[0][cg]=p[0];
  T[niw2].c[0][0]=iw; T[niw2].c[0][ce]=mul(miw2,p[1]); T[niw2].c[0][cg]=mul(miw2,p[0]);
  iv ab=add(sqr(p[2]),sqr(p[3])), ia=inv(ab);
  iv ir=mul(p[2],ia), ii=neg(mul(p[3],ia));
  T[nis[0]].c[0][0]=ir; T[nis[1]].c[0][0]=ii;
  /* d(1/S)/dS=-1/S^2, holomorphic                                           */
  iv dr=neg(sub(mul(ir,ir),mul(ii,ii))), di=neg(muld(mul(ir,ii),2));
  T[nis[0]].c[0][cr]=dr; T[nis[1]].c[0][cr]=di;
  T[nis[0]].c[0][cim]=neg(di); T[nis[1]].c[0][cim]=dr;
  T[nx].c[0][0]=singular?I(0):xstart; T[nx].c[1][0]=hstep;
  if(!singular){
    iv ix=inv(xstart), z=neg(mul(hstep,ix)), v=ix;
    for(k=0;k<N;k++){ T[nxi].c[k][0]=v; v=mul(v,z); }
    /* remainder (-h/x0)^N /x with 0<1/x<=1/x0                               */
    T[nxi].R[0]=hull(v,I(0));
  }
}
static void eval_order(int n0,int n1,int k){
  int n,i,q;
  for(n=n0;n<n1;n++){ node*z=&T[n]; unsigned m=gm(z->mask);
    if(z->op==OST||z->op==OCON||z->op==OX||z->op==OXI) continue;
    node*a=&T[z->a],*b=&T[z->b];
    if(z->c0&&k>0){ FORC(q,m) z->c[k][q]=I(0); continue; }
    switch(z->op){
    case OADD: FORC(q,m) z->c[k][q]=add(a->c[k][q],b->c[k][q]); break;
    case OSUB: FORC(q,m) z->c[k][q]=sub(a->c[k][q],b->c[k][q]); break;
    case OSC:  FORC(q,m) z->c[k][q]=muld(a->c[k][q],z->s); break;
    case OMUL: { int i0=0,i1=k; unsigned ma=gm(a->mask),mb=gm(b->mask);
      if(a->c0) i1=0;
      if(b->c0) i0=k;
      iv s[NC]; FORC(q,m) s[q]=I(0);
      for(i=i0;i<=i1;i++){ iv av=a->c[i][0], bv=b->c[k-i][0];
        s[0]=add(s[0],mul(av,bv));
        if(mb) for(q=1;q<NC;q++) if(mb>>q&1u) s[q]=add(s[q],mul(av,b->c[k-i][q]));
        if(ma) for(q=1;q<NC;q++) if(ma>>q&1u) s[q]=add(s[q],mul(a->c[i][q],bv)); }
      FORC(q,m) z->c[k][q]=s[q]; } break;
    } } }
static const iv U01={0.0,1.0};
/* ======================================================================
 * Polynomials in the family variable s, eps=ec+h s, s in [-1,1].
 * A ps encloses a function of s:  for every s the value lies in sum c_k s^k.
 * ====================================================================== */
#define D 6
typedef struct { iv c[D+1]; } ps;
static ps pcon(iv a){ ps r; int i; for(i=0;i<=D;i++) r.c[i]=I(0); r.c[0]=a; return r; }
static ps pdbl(const double*a){ ps r; int i; for(i=0;i<=D;i++) r.c[i]=I(a[i]); return r; }
static ps padd(ps a,ps b){ int i; for(i=0;i<=D;i++) a.c[i]=add(a.c[i],b.c[i]); return a; }
static ps psub(ps a,ps b){ int i; for(i=0;i<=D;i++) a.c[i]=sub(a.c[i],b.c[i]); return a; }
static ps psc(ps a,iv t){ int i; for(i=0;i<=D;i++) a.c[i]=mul(a.c[i],t); return a; }
static ps pmul(ps a,ps b){ ps r=pcon(I(0)); double ov=0; int i,j;
  for(i=0;i<=D;i++){ if(a.c[i].n==0&&a.c[i].h==0) continue;
    for(j=0;j<=D;j++){ if(b.c[j].n==0&&b.c[j].h==0) continue;
      iv t=mul(a.c[i],b.c[j]); if(i+j<=D) r.c[i+j]=add(r.c[i+j],t); else ov+=mag(t); } }
  r.c[0]=add(r.c[0],pm(ov)); return r; }
static iv prng(ps a){ iv r=a.c[0]; int k;
  for(k=1;k<=D;k++) r=add(r,(k&1)?pm(mag(a.c[k])):mul(a.c[k],U01));
  return r; }
/* 1/a: float series Q, then 1/a=Q/(aQ), |1-aQ|<=E                            */

static iv prng_sub(ps a, iv s_int){
  iv r=a.c[D]; int k; for(k=D-1;k>=0;k--) r=add(mul(r,s_int),a.c[k]); return r;
}

static ps pinv(ps a){ double q[D+1]; int i,k; q[0]=1/mid(a.c[0]);
  for(k=1;k<=D;k++){ double t=0; for(i=1;i<=k;i++) t+=mid(a.c[i])*q[k-i]; q[k]=-q[0]*t; }
  ps Q=pdbl(q); double E=mag(prng(psub(pcon(I(1)),pmul(a,Q)))), den=-(E-1);
  if(!(den>0.1)){ fail("pinv"); return Q; }
  Q.c[0]=add(Q.c[0],pm(mag(prng(Q))*E*(1.0/den))); return Q; }
static ps PC[MAXT][N];         /* Taylor coefficients in t, each a ps in s    */
static int preload; static iv Rval[ND];
/* range of sum c_k t^k on [0,1] by Horner                                   */
static iv rng(iv (*c)[NC],int q,int k0,int k1){
  iv s=I(0); int k; for(k=k1;k>=k0;k--){ s=mul(s,U01); s=add(s,c[k][q]); } return s; }
static void eval_overflow(void){
  int n,i,q,k; (void)k;
  for(n=0;n<nt;n++){ unsigned m=gm(T[n].mask);
    FORC(q,m) T[n].P[q]=T[n].c0?T[n].c[0][q]:rng(T[n].c,q,0,N-1); }
  for(n=0;n<nt;n++) if(T[n].op==OMUL){ node*z=&T[n],*a=&T[z->a],*b=&T[z->b];
    unsigned m=gm(z->mask),ma=gm(a->mask),mb=gm(b->mask);
    FORC(q,m) z->OV[q]=I(0);
    if(a->c0||b->c0) continue;
    for(k=2*N-2;k>=N;k--){ iv s[NC]; FORC(q,m) s[q]=I(0);
      for(i=k-N+1;i<N;i++){ iv av=a->c[i][0], bv=b->c[k-i][0];
        s[0]=add(s[0],mul(av,bv));
        if(mb) for(q=1;q<NC;q++) if(mb>>q&1u) s[q]=add(s[q],mul(av,b->c[k-i][q]));
        if(ma) for(q=1;q<NC;q++) if(ma>>q&1u) s[q]=add(s[q],mul(a->c[i][q],bv)); }
      FORC(q,m) z->OV[q]=add(mul(z->OV[q],U01),s[q]); } } }
static void eval_rem(void){
  int n,q;
  for(n=ns0;n<nt;n++){ node*z=&T[n],*a=&T[z->a],*b=&T[z->b];
    unsigned m=gm(z->mask),ma=gm(a->mask),mb=gm(b->mask);
    if(z->c0){ FORC(q,m) z->R[q]=I(0); continue; }
    switch(z->op){
    case OADD: FORC(q,m) z->R[q]=add(a->R[q],b->R[q]); break;
    case OSUB: FORC(q,m) z->R[q]=sub(a->R[q],b->R[q]); break;
    case OSC:  FORC(q,m) z->R[q]=muld(a->R[q],z->s); break;
    case OMUL: { iv Ra=a->R[0],Rb=b->R[0];
      iv Fa=add(a->P[0],mul(Ra,U01));          /* full range of a           */
      z->R[0]=add(z->OV[0],add(mul(Fa,Rb),mul(b->P[0],Ra)));
      for(q=1;q<NC;q++) if(m>>q&1u){ iv s=z->OV[q];
        if(mb>>q&1u) s=add(s,add(mul(Fa,b->R[q]),mul(Ra,b->P[q])));
        if(ma>>q&1u) s=add(s,add(mul(a->R[q],add(b->P[0],mul(Rb,U01))),mul(a->P[q],Rb)));
        z->R[q]=s; } } break;
    } } }
static iv fr_rng;              /* range of f over the step                    */
static iv gr_rng;
/* One step from x0 to x0+h.  out = values at the end, J = d out/d(y0,p).     */
static int step(double x0,double h,int sing,const iv y[ND],const iv p[NP],
                iv out[ND],iv J[ND][ND+NP]){
  int i,k,q,it; singular=sing; hstep=I(h); xstart=I(x0);
  set_consts(y,p);
  if(preload){ int n; for(n=0;n<nt;n++){ if(n==nx||n==nxi) continue; for(k=0;k<N;k++) T[n].c[k][0]=prng(PC[n][k]); } }
  if(!preload) for(k=0;k<N;k++){
    eval_order(ns0,nt,k);
    if(k<N-1) for(i=0;i<ND;i++){ node*s=&T[Nst[i]]; unsigned m=gm(s->mask);
      iv den=inv(I(k+1+(sing?lin[i]:0)));
      FORC(q,m){ iv r=T[rhs[i]].c[k][q];
        if(lin[i]&&!sing){ int j; iv z=I(0);     /* -m y/x                  */
          for(j=0;j<=k;j++) z=add(z,mul(T[nxi].c[j][0],s->c[k-j][q]));
          r=sub(r,muld(z,lin[i])); }
        s->c[k+1][q]=mul(mul(r,hstep),den); } } }
  /* the -m y/x term also contributes at order N-1 and in the overflow       */
  static iv lc[ND][NC],lo_[ND][NC];
  for(i=0;i<ND;i++){ node*s=&T[Nst[i]]; unsigned m=gm(s->mask);
    FORC(q,m){ lc[i][q]=T[rhs[i]].c[N-1][q]; lo_[i][q]=I(0);
      if(lin[i]&&!sing){ int j; iv z=I(0);
        for(j=0;j<N;j++) z=add(z,mul(T[nxi].c[j][0],s->c[N-1-j][q]));
        lc[i][q]=sub(lc[i][q],muld(z,lin[i]));
        for(k=2*N-2;k>=N;k--){ z=I(0);
          for(j=k-N+1;j<N;j++) z=add(z,mul(T[nxi].c[j][0],s->c[k-j][q]));
          lo_[i][q]=add(mul(lo_[i][q],U01),z); } } } }
  eval_overflow();
  static iv Rn[ND][NC]; int ok=0;
  for(it=0;it<14&&!ok;it++){
    eval_rem(); ok=1;
    for(i=0;i<ND;i++){ node*s=&T[Nst[i]]; unsigned m=gm(s->mask); int mm=sing?lin[i]:0;
      iv d0=inv(I(N+mm)), d1=mul(U01,inv(I(N+1+mm)));
      FORC(q,m){ iv r=T[rhs[i]].R[q];
        if(lin[i]&&!sing){
          iv z=add(lo_[i][q],add(mul(add(T[nxi].P[0],mul(T[nxi].R[0],U01)),s->R[q]),mul(T[nxi].R[0],s->P[q])));
          r=sub(r,muld(z,lin[i])); }
        Rn[i][q]=mul(hstep,add(mul(lc[i][q],d0),mul(r,d1)));
        if(!(Rn[i][q].n<=s->R[q].n&&Rn[i][q].h<=s->R[q].h)) ok=0; } }
    if(!ok) for(i=0;i<ND;i++){ node*s=&T[Nst[i]]; unsigned m=gm(s->mask);
      FORC(q,m){ iv r=Rn[i][q]; double e=0.1*(r.h+r.n)+0.01*mag(r)+1e-40;
        s->R[q]=I2(-(r.n+e),r.h+e); } }
  }
  if(!ok){ fail("picard"); return 0; }
  if(preload) for(i=0;i<ND;i++) Rval[i]=Rn[i][0];
  for(i=0;i<ND;i++){ node*s=&T[Nst[i]]; unsigned m=gm(s->mask);
    FORC(q,m){ iv v=Rn[i][q]; for(k=N-1;k>=0;k--) v=add(v,s->c[k][q]);
      if(q==0) out[i]=v; else J[i][q-1]=v; }
    if(grad_on) for(q=1;q<NC;q++) if(!(m>>q&1u)) J[i][q-1]=I(0); }
  if(grad_on){ node*s=&T[Nst[2]]; fr_rng=add(rng(s->c,0,0,N-1),mul(s->R[0],U01));
    s=&T[Nst[3]]; gr_rng=add(rng(s->c,0,0,N-1),mul(s->R[0],U01)); }
  if(get_mxcsr()&MX_BAD){ fail("fp exception"); return 0; }
  return 1; }

/* One step with polynomial dependence on s: Taylor coefficients in t are ps,
 * the t-remainder is enclosed by the Picard test of step() for all s.        */
static int pstep(double x0,double h,int sing,const ps y[ND],const ps p[NP],ps out[ND]){
  int i,k,n,j; static iv J0[ND][ND+NP]; iv yr[ND],pr[NP],o[ND]; static ps xi[N];
  int one=Npar[NP-1]+1;
  for(i=0;i<ND;i++) PC[Nst[i]][0]=y[i];
  for(i=0;i<NP;i++) PC[Npar[i]][0]=p[i];
  PC[one][0]=pcon(I(1)); PC[one+1][0]=pcon(I(2));
  { ps w2=padd(pcon(I(1)),pmul(p[0],p[1])), ia=pinv(padd(pmul(p[2],p[2]),pmul(p[3],p[3])));
    PC[nw2][0]=w2; PC[niw2][0]=pinv(w2);
    PC[nis[0]][0]=pmul(p[2],ia); PC[nis[1]][0]=psc(pmul(p[3],ia),I(-1)); }
  for(k=0;k<N;k++) PC[nx][k]=pcon(I(0));
  if(!sing) PC[nx][0]=pcon(I(x0));
  PC[nx][1]=pcon(I(h));
  if(!sing){ iv ix=inv(I(x0)), z=neg(mul(I(h),ix)), v=ix; for(k=0;k<N;k++){ xi[k]=pcon(v); v=mul(v,z); } }
  for(k=0;k<N;k++){
    for(n=ns0;n<nt;n++){ node*z=&T[n]; ps r;
      if(z->c0&&k>0){ PC[n][k]=pcon(I(0)); continue; }
      switch(z->op){
      case OZERO: r=pcon(I(0)); break;
      case OADD: r=padd(PC[z->a][k],PC[z->b][k]); break;
      case OSUB: r=psub(PC[z->a][k],PC[z->b][k]); break;
      case OSC:  r=psc(PC[z->a][k],I(z->s)); break;
      default: { int i0=0,i1=k; if(T[z->a].c0) i1=0; if(T[z->b].c0) i0=k;
        r=pcon(I(0)); for(i=i0;i<=i1;i++) r=padd(r,pmul(PC[z->a][i],PC[z->b][k-i])); } }
      PC[n][k]=r; }
    /* constant operands: order k>0 of a constant is zero                    */
    if(k==0) for(n=0;n<nt;n++) if(T[n].op==OCON) for(j=1;j<N;j++) PC[n][j]=pcon(I(0));
    if(k<N-1) for(i=0;i<ND;i++){ iv den=inv(I(k+1+(sing?lin[i]:0))); ps r=PC[rhs[i]][k];
      if(lin[i]&&!sing){ ps z=pcon(I(0)); for(j=0;j<=k;j++) z=padd(z,pmul(xi[j],PC[Nst[i]][k-j])); r=psub(r,psc(z,I(lin[i]))); }
      PC[Nst[i]][k+1]=psc(r,mul(I(h),den)); } }
  if(fail_flag) return 0;
  for(i=0;i<ND;i++) yr[i]=prng(y[i]);
  for(i=0;i<NP;i++) pr[i]=prng(p[i]);
  grad_on=0; preload=1; j=step(x0,h,sing,yr,pr,o,J0); preload=0; if(!j) return 0;
  for(i=0;i<ND;i++){ ps r=pcon(Rval[i]); for(k=N-1;k>=0;k--) r=padd(r,PC[Nst[i]][k]); out[i]=r; }
  return 1; }
/* ======================================================================
 * Set y = yc + C r0 + Q r  (r0: parameter box, r: error box)
 * ====================================================================== */
typedef struct { double yc[ND],pc[NP],C[ND][NZ],Cp[NP][NZ],Q[ND][ND]; iv r0[NZ],r[ND]; } set;
static int cur_att=0, nz_act=NZ;
static void set_hull(const set*s,iv y[ND],iv p[NP]){
  int i,j; for(i=0;i<ND;i++){ iv v=I(s->yc[i]);
    for(j=0;j<nz_act;j++) v=add(v,mul(I(s->C[i][j]),s->r0[j]));
    for(j=0;j<ND;j++) v=add(v,mul(I(s->Q[i][j]),s->r[j]));
    y[i]=v; }
  for(i=0;i<NP;i++){ iv v=I(s->pc[i]); for(j=0;j<nz_act;j++) v=add(v,mul(I(s->Cp[i][j]),s->r0[j])); p[i]=v; } }
/* image of the set under a map with centre value o, derivative J and exact
   extra generator columns E                                                 */
static int advance(set*s,const iv o[ND],iv J[ND][ND+NP],const double E[ND][NZ]){
  static iv JQ[ND][ND]; iv err[ND];
  int i,j,k; double B[ND][ND],nrm[ND]; int ord[ND];
  double C2[ND][NZ],y2[ND];
  for(i=0;i<ND;i++){ y2[i]=mid(o[i]); err[i]=sub(o[i],I(y2[i]));
    for(j=0;j<nz_act;j++){ iv t=I(0); for(k=0;k<ND;k++) t=add(t,mul(J[i][k],I(s->C[k][j])));
      for(k=0;k<NP;k++) t=add(t,mul(J[i][ND+k],I(s->Cp[k][j])));
      if(E[i][j]!=0) t=add(t,I(E[i][j]));
      C2[i][j]=mid(t); err[i]=add(err[i],mul(sub(t,I(C2[i][j])),s->r0[j])); }
    for(j=0;j<ND;j++){ iv t=I(0); for(k=0;k<ND;k++) t=add(t,mul(J[i][k],I(s->Q[k][j]))); JQ[i][j]=t; } }
  /* recentre the error box, then orthogonalise the longest directions first */
  for(j=0;j<ND;j++){ double w=mag(s->r[j]); nrm[j]=0; for(i=0;i<ND;i++){ B[i][j]=mid(JQ[i][j])*w; nrm[j]+=B[i][j]*B[i][j]; } ord[j]=j; }
  for(i=0;i<ND;i++) for(j=i+1;j<ND;j++) if(nrm[ord[j]]>nrm[ord[i]]){ k=ord[i];ord[i]=ord[j];ord[j]=k; }
  double Q[ND][ND]; int nq=0,u=0;
  for(j=0;j<2*ND&&nq<ND;j++){ double v[ND],n0=0,n1=0;
    if(j<ND){ for(i=0;i<ND;i++) v[i]=B[i][ord[j]]; }
    else { for(i=0;i<ND;i++) v[i]=0; v[u++]=1; }
    for(i=0;i<ND;i++) n0+=v[i]*v[i];
    if(!(n0>1e-200)) continue;
    { double c=1.0/usqrt(n0); for(i=0;i<ND;i++) v[i]*=c; }
    int pass; for(pass=0;pass<3;pass++) for(k=0;k<nq;k++){ double d=0; for(i=0;i<ND;i++) d+=Q[i][k]*v[i]; for(i=0;i<ND;i++) v[i]-=d*Q[i][k]; }
    for(i=0;i<ND;i++) n1+=v[i]*v[i];
    if(!(n1>1e-12)) continue;
    { double c=1.0/usqrt(n1); for(i=0;i<ND;i++) Q[i][nq]=v[i]*c; }
    nq++; }
  if(nq<ND){ fail("basis"); return 0; }
  double e=0; for(i=0;i<ND;i++){ double row=0; for(j=0;j<ND;j++){ iv t=I(i==j?-1:0); for(k=0;k<ND;k++) t=add(t,mul(I(Q[k][i]),I(Q[k][j]))); row+=mag(t); } e=dmax(e,row); }
  if(!(e<1e-6)){ fail("orthogonality"); return 0; }
  iv r2[ND]; double wm=0;
  for(i=0;i<ND;i++){ iv v=I(0);
    for(k=0;k<ND;k++) v=add(v,mul(I(Q[k][i]),err[k]));
    for(j=0;j<ND;j++){ iv t=I(0); for(k=0;k<ND;k++) t=add(t,mul(I(Q[k][i]),JQ[k][j])); v=add(v,mul(t,s->r[j])); }
    r2[i]=v; wm=dmax(wm,mag(v)); }
  double cor=(e*wm)*1.00001;                       /* >= e*wm/(1-e)          */
  for(i=0;i<ND;i++) s->r[i]=add(r2[i],pm(cor));
  memcpy(s->Q,Q,sizeof Q); memcpy(s->C,C2,sizeof C2); memcpy(s->yc,y2,sizeof y2);
  if(get_mxcsr()&MX_BAD){ fail("fp exception"); return 0; }
  return 1; }
/* y(s)=Y(s)+C r0+Q r, p(s)=Pp(s)+Cp r0; the set d carries the deviation      */
typedef struct { set d; double Y[ND][D+1],Pp[NP][D+1]; } pset;
/* smax: largest coefficient radius, diagnostic only                         */
static int ps_step(pset*S,double x0,double h,int sing,const iv*clip){
  static const double E0[ND][NZ]; static ps y[ND],p[NP],out[ND]; static iv J[ND][ND+NP];
  iv dv[ND],dp[NP],yq[ND],pq[NP],o[ND],dum[ND]; int i,k;
  for(i=0;i<ND;i++) y[i]=pdbl(S->Y[i]);
  for(i=0;i<NP;i++) p[i]=pdbl(S->Pp[i]);
  if(!pstep(x0,h,sing,y,p,out)) return 0;
  set_hull(&S->d,dv,dp);
  { int Ms = (cur_att==0) ? 1 : (sing ? 16 : (x0 < 2.5 ? 8 : 2)), r_, a_, b_;
    static iv Jtmp[ND][ND+NP]; iv fr_all=I(0), gr_all=I(0);
    for(r_=0; r_<Ms; r_++){
      iv sint = I2(-1.0 + 2.0*r_/Ms, -1.0 + 2.0*(r_+1)/Ms);
      for(i=0;i<NP;i++){ iv c=prng_sub(p[i],sint); pq[i]=hull(c,add(c,dp[i])); }
      for(i=0;i<ND;i++){ iv c=prng_sub(y[i],sint); if(i>=4){ yq[i]=c; continue; }
        iv v=add(c,dv[i]);
        (void)clip;
        yq[i]=hull(c,v); }
      grad_on=1; if(!step(x0,h,sing,yq,pq,dum,Jtmp)) return 0;
      if(r_==0){ memcpy(J,Jtmp,sizeof J); fr_all=fr_rng; gr_all=gr_rng; }
      else {
        for(a_=0;a_<ND;a_++) for(b_=0;b_<ND+NP;b_++) J[a_][b_]=hull(J[a_][b_],Jtmp[a_][b_]);
        fr_all=hull(fr_all,fr_rng); gr_all=hull(gr_all,gr_rng);
      }
    }
    fr_rng=fr_all; gr_rng=gr_all;
  }
  for(i=0;i<ND;i++){ double r=0; for(k=0;k<=D;k++){ S->Y[i][k]=mid(out[i].c[k]); r+=mag(sub(out[i].c[k],I(S->Y[i][k]))); } o[i]=pm(r); }
  int rc=1; rc=advance(&S->d,o,J,E0);
  return rc; }
static int set_step(set*s,double x0,double h,int sing,const iv ybox[ND],const iv pbox[NP]){
  static const double E0[ND][NZ];
  iv yc[ND],pc[NP],o[ND],J[ND][ND+NP],dum[ND]; int i;
  for(i=0;i<ND;i++) yc[i]=I(s->yc[i]);
  for(i=0;i<NP;i++) pc[i]=I(s->pc[i]);
  grad_on=0; if(!step(x0,h,sing,yc,pc,o,J)) return 0;
  /* The mode block is linear: Phi(q,Y)=M(q)Y.  Hence Phi(q,Y)-Phi(qc,Yc)
     = M(q)(Y-Yc)+d_q Phi(q~,Yc)(q-qc), and the derivative run may keep the
     modes at the point centre Yc while the background q runs over its box.   */
  iv yq[ND]; for(i=0;i<ND;i++) yq[i]=i<4?ybox[i]:I(s->yc[i]);
  grad_on=1; if(!step(x0,h,sing,yq,pbox,dum,J)) return 0;
  return advance(s,o,J,E0); }

/* ======================================================================
 * Tail: trial logarithmic derivatives rho(t)=sum c_k (t/Tm)^k, t=1/x
 * ====================================================================== */
typedef struct { double Tm; double cr[KP],ci_[KP],c1r[KP],c1i[KP]; int kind; double pc[6],p1[6]; } tail; /* kind 0 f, +1 u+, -1 u- */
/* dual numbers in 7 seeds: t,eps,G,SR,SI,m,j                                */
#define NS 7
typedef struct { iv v,d[NS]; } du;
static du dcon(double x){ du r; int i; r.v=I(x); for(i=0;i<NS;i++) r.d[i]=I(0); return r; }
static du dvar(iv x,int k){ du r=dcon(0); r.v=x; r.d[k]=I(1); return r; }
static du dadd(du a,du b){ int i; a.v=add(a.v,b.v); for(i=0;i<NS;i++) a.d[i]=add(a.d[i],b.d[i]); return a; }
static du dsub(du a,du b){ int i; a.v=sub(a.v,b.v); for(i=0;i<NS;i++) a.d[i]=sub(a.d[i],b.d[i]); return a; }
static du dmul(du a,du b){ du r; int i; r.v=mul(a.v,b.v); for(i=0;i<NS;i++) r.d[i]=add(mul(a.v,b.d[i]),mul(a.d[i],b.v)); return r; }
static du dinv(du a){ du r; int i; iv q; r.v=inv(a.v); q=neg(sqr(r.v)); for(i=0;i<NS;i++) r.d[i]=mul(q,a.d[i]); return r; }
typedef struct { du r,i; } dc;
/* frozen-vacuum coefficients: P0=2t+2 eps m A t^2 and q                      */
static void coef(const iv s[NS],int kind,du*P,dc*q){
  du t=dvar(s[0],0),e=dvar(s[1],1),G=dvar(s[2],2),Sr=dvar(s[3],3),Si=dvar(s[4],4),m=dvar(s[5],5),j=dvar(s[6],6);
  du one=dcon(1),two=dcon(2);
  du mt=dmul(two,dmul(m,t)), B=dsub(one,dmul(e,mt)), A=dinv(B);
  du J=dadd(one,dmul(e,j)), C=dmul(A,dinv(J));                   /* C=1/(JB) */
  /* c=(j-2mt-2 eps j m t) C                                                 */
  du c=dmul(dsub(dsub(j,mt),dmul(e,dmul(j,mt))),C);
  du w2=dadd(one,dmul(e,G)), k=dsub(G,dmul(w2,c));
  *P=dadd(dmul(two,t),dmul(e,dmul(mt,dmul(A,t))));
  q->r=dsub(dcon(0),dmul(A,k)); q->i=dcon(0);
  if(kind){ du AC=dmul(A,C), iw=dinv(w2);
    du s2r=dsub(dmul(Sr,Sr),dmul(Si,Si)), s2i=dmul(two,dmul(Sr,Si));
    du er=dmul(e,dmul(iw,s2r)), ei=dmul(e,dmul(iw,s2i));
    /* -+2iS : kind + -> -2iS = 2Si - 2i Sr                                  */
    du a=dmul(two,Si), b=dmul(two,Sr);
    if(kind>0){ er=dadd(er,a); ei=dsub(ei,b); } else { er=dsub(er,a); ei=dadd(ei,b); }
    q->r=dadd(q->r,dmul(AC,er)); q->i=dmul(AC,ei); } }
static dc rho_du(const tail*T_,iv t){           /* value and t-derivative     */
  dc r; r.r=dcon(0); r.i=dcon(0); du z; { int l; iv s2=muld(inv(I(T_->Tm)),2); for(l=0;l<NS;l++) z.d[l]=I(0);
    z.v=sub(mul(t,s2),I(1)); z.d[0]=s2; }
  int k; for(k=KP-1;k>=0;k--){ r.r=dadd(dmul(r.r,z),dcon(T_->cr[k])); r.i=dadd(dmul(r.i,z),dcon(T_->ci_[k])); }
  return r; }
static ci rho_at(const tail*T_,double t){ dc r=rho_du(T_,I(t)); ci z; z.r=r.r.v; z.i=r.i.v; return z; }
static double fsqrt(double x){ if(!(x>0)) return 0; return usqrt(x); }
static int csolve(int n,double Ar[KP][KP+1],double Ai[KP][KP+1]){
  int i,j,k; for(i=0;i<n;i++){ int p=i; double b=0; for(k=i;k<n;k++){ double v=Ar[k][i]*Ar[k][i]+Ai[k][i]*Ai[k][i]; if(v>b){b=v;p=k;} }
    if(!(b>0)) return 0;
    for(j=i;j<=n;j++){ double t=Ar[i][j];Ar[i][j]=Ar[p][j];Ar[p][j]=t; t=Ai[i][j];Ai[i][j]=Ai[p][j];Ai[p][j]=t; }
    for(k=0;k<n;k++) if(k!=i){ double mr=(Ar[k][i]*Ar[i][i]+Ai[k][i]*Ai[i][i])/b, mi=(Ai[k][i]*Ar[i][i]-Ar[k][i]*Ai[i][i])/b;
      for(j=i;j<=n;j++){ double x=Ar[i][j],y=Ai[i][j]; Ar[k][j]-=mr*x-mi*y; Ai[k][j]-=mr*y+mi*x; } } }
  for(i=0;i<n;i++){ double b=Ar[i][i]*Ar[i][i]+Ai[i][i]*Ai[i][i], x=Ar[i][n],y=Ai[i][n]; Ar[i][n]=(x*Ar[i][i]+y*Ai[i][i])/b; Ai[i][n]=(y*Ar[i][i]-x*Ai[i][i])/b; }
  return 1; }
/* float hint: collocation Newton for  -t^2 rho_t+rho^2+P rho-q=0            */
static double fcos(double x){ double s=1,t=1; int k; for(k=1;k<20;k++){ t*=-x*x/((2*k-1)*(2.0*k)); s+=t; } return s; }
static void make_tail(tail*T_,int kind,double Tm,const double par[6]){
  double nd[KP]; { int l; for(l=0;l<KP;l++) nd[l]=fcos(3.14159265358979*(KP-1-l)/(KP-1)); }   /* in [-1,1]   */
  double Pv[KP],qr[KP],qi[KP],Ar[KP][KP+1],Ai[KP][KP+1]; int i,k,it;
  T_->Tm=Tm; T_->kind=kind; for(k=0;k<6;k++) T_->pc[k]=par[k]; for(k=0;k<KP;k++) T_->c1r[k]=T_->c1i[k]=0;
  for(k=0;k<6;k++) T_->p1[k]=0;
  for(i=0;i<KP;i++){ iv s[NS]; du P; dc q; s[0]=I(dmax(0,0.5*Tm*(1+nd[i]))); for(k=0;k<6;k++) s[k+1]=I(par[k]);
    coef(s,kind,&P,&q); Pv[i]=mid(P.v); qr[i]=mid(q.r.v); qi[i]=mid(q.i.v); }
  for(it=0;it<14;it++){
    for(i=0;i<KP;i++){ double t=0.5*Tm*(1+nd[i]),r=0,im=0,dr=0,di=0,pw=1;
      if(it==0){ double ab=fsqrt(qr[i]*qr[i]+qi[i]*qi[i]); r=-fsqrt(0.5*(ab+qr[i])); im=r!=0?qi[i]/(2*r):0;
        if(r>-0.05) r=-0.05;
        for(k=0;k<KP;k++){ Ar[i][k]=pw; Ai[i][k]=0; pw*=nd[i]; } Ar[i][KP]=r-t; Ai[i][KP]=im; continue; }
      for(k=KP-1;k>=0;k--){ r=r*nd[i]+T_->cr[k]; im=im*nd[i]+T_->ci_[k]; }
      for(k=KP-1;k>=1;k--){ dr=dr*nd[i]+k*T_->cr[k]; di=di*nd[i]+k*T_->ci_[k]; }
      dr*=2/Tm; di*=2/Tm;
      double Rr=-t*t*dr+r*r-im*im+Pv[i]*r-qr[i], Ri=-t*t*di+2*r*im+Pv[i]*im-qi[i];
      double pd=0;
      for(k=0;k<KP;k++){ Ar[i][k]=-t*t*pd*2/Tm+(2*r+Pv[i])*pw; Ai[i][k]=2*im*pw; pd=(k+1)*pw; pw*=nd[i]; }
      Ar[i][KP]=-Rr; Ai[i][KP]=-Ri; }
    if(!csolve(KP,Ar,Ai)){ fail("tail hint"); return; }
    for(k=0;k<KP;k++){ if(it==0){ T_->cr[k]=Ar[k][KP]; T_->ci_[k]=Ai[k][KP]; } else { T_->cr[k]+=Ar[k][KP]; T_->ci_[k]+=Ai[k][KP]; } } } }
typedef struct { double R,nu,nx,gap,rm,Px; } tb;
typedef struct { double ec,h,z[NU]; int real,nb; double Xb,X,Xk[NBM]; } leaf;
typedef struct { iv eps,G,SR,SI,bR,bI,m,j; double df,d; int nodes; double zero_lo,zero_hi; double fX,gapu; } res;
static int verbose=0;
static void init_set(set*s,const leaf*L){
  int i; double z4=(double)(long long)(L->z[4]*0x1p40)*0x1p-40; memset(s,0,sizeof *s); for(i=0;i<ND;i++) s->Q[i][i]=1;
  for(i=0;i<ND;i++) s->r[i]=I(0);
  for(i=0;i<NZ;i++) s->r0[i]=I(0);
  s->yc[2]=1; s->pc[0]=L->ec; s->pc[1]=L->z[0]; s->pc[2]=L->z[1]; s->pc[3]=L->z[2]; 
  /* u+- = 1 +- i b0; b0 imaginary part on a 2^-40 grid: 1+-z[4] are exact   */
  s->yc[4]=1-z4; s->yc[5]=L->z[3]; s->yc[8]=1+z4; s->yc[9]=-L->z[3]; }
static int fine_origin=0;
static double next_h(double x){ return (fine_origin&&x<0.5)?0.0625:(x<2.0?0.125:0.25); }

/* parameters at x: m=x^2 b/(2A), j=(a+c)/C                                   */
static void mj(double x,const iv y[ND],iv e,iv*m,iv*j,iv*A,iv*C){
  iv X=I(x),a=mul(X,y[0]); *A=add(I(1),mul(e,a)); *C=sub(I(1),mul(e,y[1]));
  *m=muld(mul(mul(X,a),inv(*A)),0.5); *j=mul(add(a,y[1]),inv(*C)); }
/* bounds after x0 for a background inside |g-rho f|<=df f, f(x0)<=fb         */
typedef struct { double Dm,Dj,Am,Cm,km,Jm; } bgb;
static int bg_bounds(double x0,double fb,double kap,double nu,iv e,iv G,iv m,iv j,bgb*o){
  int it; double Dm=0,Dj=0; double tn=2*nu; tn=-((-2.0)*nu); (void)tn;
  /* lower bound of 2nu is 2nu exactly                                        */
  double n2=2*nu, i1=1/n2, i2=i1*i1, i3=i2*i1;
  double Ix=x0*i1+i2, Ix2=x0*x0*i1+2*x0*i2+2*i3, F=fb*fb;
  for(it=0;it<30;it++){
    iv M_=I2(lo(m),m.h+Dm), J_=I2(lo(j),j.h+Dj);
    iv t=I2(0,(1.0/x0)), B=sub(I(1),muld(mul(e,mul(M_,t)),2)), A=inv(B), J=add(I(1),mul(e,J_)), C=mul(A,inv(J));
    iv c=mul(sub(sub(J_,muld(mul(M_,t),2)),muld(mul(mul(e,J_),mul(M_,t)),2)),C);
    iv w2=add(I(1),mul(e,G)), k=sub(G,mul(w2,c));
    double Am=mag(A),Cm=mag(C),km=mag(k),Jm=mag(J),em=mag(e),wm=mag(w2);
    double d1=0.5*Ix2*F*((2+em*km)+em*kap*kap), d2=2*Jm*Ix*F*(Am*wm*Cm+em*kap*kap);
    o->Am=Am;o->Cm=Cm;o->km=km;o->Jm=Jm;
    if(d1<=Dm&&d2<=Dj){ o->Dm=Dm;o->Dj=Dj; return !fail_flag; }
    Dm=1.05*d1; Dj=1.05*d2; }
  fail("tail background"); return 0; }

typedef struct { set sb,sx,sk[NBM]; tail tf,tp,tm; } runout;
static int invn(int n,double A[NU][NU],double V[NU][NU]){
  double B[NU][2*NU]; int i,j,k; for(i=0;i<n;i++) for(j=0;j<n;j++){ B[i][j]=A[i][j]; B[i][n+j]=i==j; }
  for(i=0;i<n;i++){ int p=i; for(k=i;k<n;k++) if(dabs(B[k][i])>dabs(B[p][i])) p=k; if(B[p][i]==0) return 0;
    for(j=0;j<2*n;j++){ double t=B[i][j];B[i][j]=B[p][j];B[p][j]=t; }
    double c=1/B[i][i]; for(j=0;j<2*n;j++) B[i][j]*=c;
    for(k=0;k<n;k++) if(k!=i){ double m=B[k][i]; for(j=0;j<2*n;j++) B[k][j]-=m*B[i][j]; } }
  for(i=0;i<n;i++) for(j=0;j<n;j++) V[i][j]=B[i][n+j];
  return 1; }
static void frow(int row,const runout*o,double Xb,double X,iv w[ND]){
  int i; for(i=0;i<ND;i++) w[i]=I(0);
  (void)Xb; if(row==0){ ci r=rho_at(&o->tf,1.0/X); w[3]=I(1); w[2]=neg(r.r); return; }
  int u=row<=2?4:8; ci r=rho_at(u==4?&o->tp:&o->tm,1.0/X);
  if((row&1)==1){ w[u+2]=I(1); w[u]=neg(r.r); w[u+1]=r.i; }       /* real    */
  else { w[u+3]=I(1); w[u+1]=neg(r.r); w[u]=neg(r.i); } }         /* imag    */
/* apply interval row to the set: constant part, coefficients, error          */
static void row_eval(const set*s,const iv w[ND],iv*c0,iv cj[NZ],iv*er){
  int i,j; *c0=I(0); *er=I(0);
  for(i=0;i<ND;i++) *c0=add(*c0,mul(w[i],I(s->yc[i])));
  for(j=0;j<nz_act;j++){ cj[j]=I(0); for(i=0;i<ND;i++) cj[j]=add(cj[j],mul(w[i],I(s->C[i][j]))); }
  for(j=0;j<ND;j++){ iv t=I(0); for(i=0;i<ND;i++) t=add(t,mul(w[i],I(s->Q[i][j]))); *er=add(*er,mul(t,s->r[j])); } }

/* unknown i -> index in z (real leaves: SI=0, bI=0, u-=conj u+)            */
static int zix(const leaf*L,int i){ static const int r3[3]={0,1,3}; if(!L->real) return i; if(i<3) return r3[i];
  i-=3; return 5+12*(i/8)+i%8; }
/* background unknown / row?                                                 */
static int isbg(const leaf*L,int i){ int base=L->real?3:5, nc=L->real?8:12; return i<base?i==0:(i-base)%nc<4; }
/* break point b: the whole state is replaced by the unknowns of that break  */
static void reset_set(set*s,const leaf*L,int b,const double g[ND][NZ]){
  int i,j,nc=L->real?8:12; 
  for(i=0;i<ND;i++){ int q=i<nc?i:i-4; double sg=(i>=nc&&(i&1))?-1:1;
    s->yc[i]=sg*L->z[5+12*b+q]; for(j=0;j<NZ;j++) s->C[i][j]=sg*g[q][j];
    for(j=0;j<ND;j++) s->Q[i][j]=i==j;
    s->r[i]=I(0); } }
/* trial logarithmic derivative, polynomial in s and in z=2t/Tm-1 */
typedef struct { double Tm; double cr[KP][D+1],ci_[KP][D+1]; int kind; } ptail;
typedef struct { ps v,d; } pt;                    /* value and d/dt */
static pt ptp(ps a){ pt r; r.v=a; r.d=pcon(I(0)); return r; }
static pt ptadd(pt a,pt b){ a.v=padd(a.v,b.v); a.d=padd(a.d,b.d); return a; }
static pt ptsub(pt a,pt b){ a.v=psub(a.v,b.v); a.d=psub(a.d,b.d); return a; }
static pt ptmul(pt a,pt b){ pt r; r.v=pmul(a.v,b.v); r.d=padd(pmul(a.v,b.d),pmul(a.d,b.v)); return r; }
static pt ptinv(pt a){ pt r; r.v=pinv(a.v); r.d=psc(pmul(pmul(r.v,r.v),a.d),I(-1)); return r; }
static void coefp(iv t,const ps p[6],int kind,pt*P,pt*qr,pt*qi){
  pt T_=ptp(pcon(t)),e=ptp(p[0]),G=ptp(p[1]),Sr=ptp(p[2]),Si=ptp(p[3]),m=ptp(p[4]),j=ptp(p[5]);
  pt one=ptp(pcon(I(1))),two=ptp(pcon(I(2))); T_.d=pcon(I(1));
  pt mt=ptmul(two,ptmul(m,T_)),B=ptsub(one,ptmul(e,mt)),A=ptinv(B);
  pt J=ptadd(one,ptmul(e,j)),C=ptmul(A,ptinv(J));
  pt c=ptmul(ptsub(ptsub(j,mt),ptmul(e,ptmul(j,mt))),C);
  pt w2=ptadd(one,ptmul(e,G)),k=ptsub(G,ptmul(w2,c));
  *P=ptadd(ptmul(two,T_),ptmul(e,ptmul(mt,ptmul(A,T_))));
  *qr=ptsub(ptp(pcon(I(0))),ptmul(A,k)); *qi=ptp(pcon(I(0)));
  if(kind){ pt AC=ptmul(A,C),ei0=ptmul(e,ptinv(w2)),a=ptmul(two,Si),b=ptmul(two,Sr);
    pt er=ptmul(ei0,ptsub(ptmul(Sr,Sr),ptmul(Si,Si))),ei=ptmul(ei0,ptmul(b,Si));
    if(kind>0){ er=ptadd(er,a); ei=ptsub(ei,b); } else { er=ptsub(er,a); ei=ptadd(ei,b); }
    *qr=ptadd(*qr,ptmul(AC,er)); *qi=ptmul(AC,ei); } }
static ps horner(const double c[KP][D+1],double Tm,iv t,int der){
  ps o; iv iT=muld(inv(I(Tm)),2),z=sub(mul(t,iT),I(1)); int i,k;
  for(i=0;i<=D;i++){ iv v=I(0); for(k=KP-1;k>=der;k--){ double f=der==0?1:der==1?k:k*(k-1.0); v=add(mul(v,z),mul(I(f),I(c[k][i]))); }
    if(der>0) v=mul(v,iT);
    if(der>1) v=mul(v,iT);
    o.c[i]=v; }
  return o; }
static double cm2(iv a,iv b){ ci z; z.r=a; z.i=b; return cmag(z); }
static tb ptail_bounds(const ptail*T_,const ps par[6]){
  tb o; int i,ns=T_->kind<0?384:T_->kind>0?96:48; o.R=0;o.rm=0;o.Px=0;o.nx=-1e300;o.nu=1e300;o.gap=1e300;
  for(i=0;i<ns;i++){ iv t=mul(I(T_->Tm),mul(I2(i,i+1),inv(I(ns)))); if(i==0) t.n=0;
    iv tc=I(mid(t)),dt=sub(t,tc),t2c=sqr(tc),t2=sqr(t); pt P,qr,qi,Pc,qrc,qic;
    coefp(t,par,T_->kind,&P,&qr,&qi); coefp(tc,par,T_->kind,&Pc,&qrc,&qic);
    ps r=horner(T_->cr,T_->Tm,tc,0),m=horner(T_->ci_,T_->Tm,tc,0),rt=horner(T_->cr,T_->Tm,tc,1),mt=horner(T_->ci_,T_->Tm,tc,1);
    ps Rr=psub(padd(padd(psc(rt,neg(t2c)),psub(pmul(r,r),pmul(m,m))),pmul(Pc.v,r)),qrc.v);
    ps Ri=psub(padd(padd(psc(mt,neg(t2c)),psc(pmul(r,m),I(2))),pmul(Pc.v,m)),qic.v);
    r=horner(T_->cr,T_->Tm,t,0); m=horner(T_->ci_,T_->Tm,t,0); rt=horner(T_->cr,T_->Tm,t,1); mt=horner(T_->ci_,T_->Tm,t,1);
    ps r2=horner(T_->cr,T_->Tm,t,2),m2=horner(T_->ci_,T_->Tm,t,2); iv tt=muld(t,2);
    ps Dr=psub(padd(padd(psc(padd(psc(r2,t2),psc(rt,tt)),I(-1)),psc(psub(pmul(r,rt),pmul(m,mt)),I(2))),padd(pmul(P.d,r),pmul(P.v,rt))),qr.d);
    ps Di=psub(padd(padd(psc(padd(psc(m2,t2),psc(mt,tt)),I(-1)),psc(padd(pmul(r,mt),pmul(m,rt)),I(2))),padd(pmul(P.d,m),pmul(P.v,mt))),qi.d);
    iv Rx=add(prng(Rr),mul(prng(Dr),dt)),Ry=add(prng(Ri),mul(prng(Di),dt)),vr=prng(r),vi=prng(m),Pv=prng(P.v);
    o.R=dmax(o.R,cm2(Rx,Ry)); o.rm=dmax(o.rm,cm2(vr,vi)); o.Px=dmax(o.Px,mag(Pv));
    double nl=-vr.h; if(!(nl>=o.nu)) o.nu=nl; o.nx=dmax(o.nx,vr.n);
    double g=-(prng(padd(psc(r,I(2)),P.v))).h; if(!(g>=o.gap)) o.gap=g; }
  return o; }
static double V[NU][NU],Zc[NU][D+1]; static ptail PTf,PTp,PTm;
static const set*rowset(const runout*o,const leaf*L,int i,iv w[ND]){
  int base=L->real?3:5,nc=L->real?8:12,j; if(i<base){ frow(i,o,L->Xb,L->X,w); return i?&o->sx:&o->sb; }
  for(j=0;j<ND;j++) w[j]=I(0);
  w[(i-base)%nc]=I(1);
  return &o->sk[(i-base)/nc]; }
/* untrusted: Newton at the leaf centre, gives z, V */
static int polish(leaf*L){
  int base=L->real?3:5,nc=L->real?8:12,nu=base+nc*L->nb,i,j,k,pol,col[NU]; static runout O; static set cur; static double DF[NU][NU],gen[ND][NZ];
  double x,h,pp[6]={0}; iv yb[ND],pb[NP],yy[ND],m,jj,A,C,w[ND],c0,cj[NZ],er; for(i=0;i<nu;i++) col[i]=1+zix(L,i);
  for(pol=0;pol<8;pol++){ init_set(&cur,L); for(i=0;i<4;i++) cur.Cp[i][i]=1;
    for(x=0;x<L->X;x+=h){ h=x==0?(fine_origin?0.25:0.5):next_h(x); set_hull(&cur,yb,pb); if(!set_step(&cur,x,h,x==0,yb,pb)) return 0; }
    for(i=0;i<ND;i++) yy[i]=I(cur.yc[i]);
    mj(x,yy,I(L->ec),&m,&jj,&A,&C);
    { double q[6]={L->ec,L->z[0],L->z[1],L->z[2],mid(m),mid(jj)}; memcpy(pp,q,sizeof q); }
    make_tail(&O.tf,0,1.0/L->X,pp); if(fail_flag) return 0;
    frow(0,&O,L->Xb,L->X,w); row_eval(&cur,w,&c0,cj,&er); double dG=-mid(c0)/mid(cj[1]); L->z[0]+=dG;
    if(verbose) fprintf(stderr,"  G %d %.2e\n",pol,dG);
    if(dabs(dG)<1e-11) break; }
  for(pol=0;pol<8;pol++){ init_set(&cur,L); for(i=0;i<4;i++) cur.Cp[i][i]=1; cur.C[5][4]=1; cur.C[9][4]=-1; cur.C[4][5]=-1; cur.C[8][5]=1;
    for(x=0;;x+=h){ h=x==0?(fine_origin?0.25:0.5):next_h(x);
      for(k=0;k<L->nb;k++) if(x==L->Xk[k]){ O.sk[k]=cur;
        if(pol==0){ double*zk=L->z+5+12*k; for(i=0;i<ND;i++) zk[i]=cur.yc[i]; make_tail(&O.tp,1,1.0/x,pp); if(fail_flag) return 0;
          ci q=rho_at(&O.tp,1.0/x); double a=mid(q.r),b=mid(q.i); zk[6]=a*zk[4]-b*zk[5]; zk[7]=a*zk[5]+b*zk[4]; }
        memset(gen,0,sizeof gen); for(i=0;i<nc;i++) gen[i][6+12*k+i]=1; reset_set(&cur,L,k,(const double(*)[NZ])gen); }
      if(x==L->X) break;
      set_hull(&cur,yb,pb);
      if(!set_step(&cur,x,h,x==0,yb,pb)) return 0; }
    O.sb=O.sx=cur; for(i=0;i<ND;i++) yy[i]=I(cur.yc[i]);
    mj(x,yy,I(L->ec),&m,&jj,&A,&C);
    { double q[6]={L->ec,L->z[0],L->z[1],L->z[2],mid(m),mid(jj)}; memcpy(pp,q,sizeof q); }
    make_tail(&O.tf,0,1.0/L->X,pp); make_tail(&O.tp,1,1.0/L->X,pp); make_tail(&O.tm,-1,1.0/L->X,pp); if(fail_flag) return 0;
    double F0[NU]; for(i=0;i<nu;i++){ const set*q=rowset(&O,L,i,w); row_eval(q,w,&c0,cj,&er);
      if(i>=base){ c0=sub(c0,I(L->z[zix(L,i)])); cj[col[i]]=sub(cj[col[i]],I(1)); }
      F0[i]=mid(c0); for(j=0;j<nu;j++) DF[i][j]=(isbg(L,i)&&!isbg(L,j))?0:mid(cj[col[j]]); }
    if(!invn(nu,DF,V)){ fail("jacobian"); return 0; }
    for(i=0;i<nu;i++) for(j=0;j<nu;j++) if(isbg(L,i)&&!isbg(L,j)) V[i][j]=0;
    double mx=0; for(i=0;i<nu;i++){ double d=0; for(j=0;j<nu;j++) d-=V[i][j]*F0[j]; int q=zix(L,i); L->z[q]+=d; mx=dmax(mx,dabs(d)/(1+dabs(L->z[q]))); }
    if(verbose) fprintf(stderr,"  polish %d %.3e\n",pol,mx);
    if(mx<1e-10) return 1; }
  return 1; }
/* untrusted: chord Newton with V at eps=ec+h s, by plain value runs */
static int node_solve(const leaf*L,double s,double*z,tail T3[3]){
  int base=L->real?3:5,nc=L->real?8:12,nu=base+nc*L->nb,i,j,k,it; double ec=L->ec+L->h*s,h,x,y[ND],p[NP],yk[NBM][ND],mx=1; iv yi[ND],pi[NP],o[ND],m,jj,A,C; static iv J[ND][ND+NP];
  for(it=0;it<25;it++){ for(i=0;i<ND;i++) y[i]=0; y[2]=1; y[4]=1-z[4]; y[5]=z[3]; y[8]=1+z[4]; y[9]=-z[3]; p[0]=ec; p[1]=z[0]; p[2]=z[1]; p[3]=z[2]; for(i=0;i<NP;i++) pi[i]=I(p[i]);
    for(x=0;;x+=h){ h=x==0?(fine_origin?0.25:0.5):next_h(x);
      for(k=0;k<L->nb;k++) if(x==L->Xk[k]){ for(i=0;i<ND;i++) yk[k][i]=y[i]; for(i=0;i<ND;i++){ int q=i<nc?i:i-4; y[i]=((i>=nc&&(i&1))?-1:1)*z[5+12*k+q]; } }
      if(x==L->X) break;
      for(i=0;i<ND;i++) yi[i]=I(y[i]);
      grad_on=0;
      if(!step(x,h,x==0,yi,pi,o,J)) return 0;
      for(i=0;i<ND;i++) y[i]=mid(o[i]); }
    for(i=0;i<ND;i++) yi[i]=I(y[i]);
    mj(x,yi,pi[0],&m,&jj,&A,&C);
    double pp[6]={ec,z[0],z[1],z[2],mid(m),mid(jj)},F[NU];
    for(k=0;k<3;k++) make_tail(&T3[k],k==0?0:k==1?1:-1,1.0/L->X,pp);
    if(fail_flag) return 0;
    { ci r=rho_at(&T3[0],1.0/L->X); F[0]=y[3]-mid(r.r)*y[2]; }
    for(k=0;k<(L->real?1:2);k++){ int u=k?8:4; ci r=rho_at(&T3[1+k],1.0/L->X); double a=mid(r.r),b=mid(r.i); F[1+2*k]=y[u+2]-a*y[u]+b*y[u+1]; F[2+2*k]=y[u+3]-a*y[u+1]-b*y[u]; }
    for(i=base;i<nu;i++) F[i]=yk[(i-base)/nc][(i-base)%nc]-z[zix(L,i)];
    mx=0; double dz[NU]; for(i=0;i<nu;i++){ dz[i]=0; for(j=0;j<nu;j++) dz[i]-=V[i][j]*F[j]; }
    for(i=0;i<nu;i++){ int q=zix(L,i); z[q]+=dz[i]; mx=dmax(mx,dabs(dz[i])/(1+dabs(z[q]))); }
    if(mx<3e-12) return 1; }
  if(verbose) fprintf(stderr,"  node s=%.3f left %.1e\n",s,mx);
  if(!(mx<1e-8)){ fail("node hint"); return 0; }
  return 1; }
static int hints(const leaf*L){
  static const double sn[D+1]={0,0.433883739117558,-0.433883739117558,0.781831482468030,-0.781831482468030,0.974927912181824,-0.974927912181824};
  static double zz[D+1][NU]; static tail T3[D+1][3]; double M[D+1][2*(D+1)]; int i,j,k,l,n=D+1;
  for(l=0;l<n;l++){ memcpy(zz[l],L->z,sizeof zz[l]); if(!node_solve(L,sn[l],zz[l],T3[l])) return 0; }
  for(i=0;i<n;i++){ double t=1; for(j=0;j<n;j++){ M[i][j]=t; t*=sn[i]; M[i][n+j]=i==j; } }
  for(i=0;i<n;i++){ int p=i; for(k=i;k<n;k++) if(dabs(M[k][i])>dabs(M[p][i])) p=k; for(j=0;j<2*n;j++){ double t=M[i][j]; M[i][j]=M[p][j]; M[p][j]=t; }
    double c=1/M[i][i]; for(j=0;j<2*n;j++) M[i][j]*=c; for(k=0;k<n;k++) if(k!=i){ double q=M[k][i]; for(j=0;j<2*n;j++) M[k][j]-=q*M[i][j]; } }
#define FIT(dst,src) do{ for(k=0;k<n;k++){ double t=0; for(l=0;l<n;l++) t+=M[k][n+l]*(src); (dst)[k]=t; } }while(0)
  for(i=0;i<NU;i++) FIT(Zc[i],zz[l][i]);
  Zc[4][0]=(double)(long long)(Zc[4][0]*0x1p40)*0x1p-40;      /* 1+-bI exact */
  ptail*P[3]={&PTf,&PTp,&PTm}; for(j=0;j<3;j++){ P[j]->Tm=1.0/L->X; P[j]->kind=j==0?0:j==1?1:-1;
    for(i=0;i<KP;i++){ FIT(P[j]->cr[i],T3[l][j].cr[i]); FIT(P[j]->ci_[i],T3[l][j].ci_[i]); } }
  return 1; }
static ps pdev(const double*a,iv d){ ps r=pdbl(a); r.c[0]=add(r.c[0],d); return r; }
static ps widen(ps a,double r){ a.c[0]=add(a.c[0],I2(0,r)); return a; }
/* |c0+er+sum_j cj r0_j - r0_i| for unknown i */
static double rowneed(iv c0,const iv cj[NZ],iv er,const set*s,int i,int nu){ iv t=add(c0,er); int j;
  for(j=1;j<=nu;j++) t=add(t,mul(j==1+i?sub(cj[j],I(1)):cj[j],s->r0[j]));
  return mag(t); }
static int certify(leaf*L,res*R_){
  int base=L->real?3:5,nc=L->real?8:12,nu=base+nc*L->nb,i,j,k,att; double bx[NU]={0}; memset(R_,0,sizeof *R_);
  L->Xb=L->X; nz_act=1+nu; fine_origin=(L->ec>=0.23); if(!polish(L)||!hints(L)||fail_flag) return 0;
  for(att=0;att<8;att++){ cur_att=att; static pset S; set*d=&S.d; double x,h,need[NU]={0},zl=0,zh=0; int nodes=0,zstate=0,bad=0; iv dv[ND],dp4[NP],w[ND],c0,cj[NZ],er;
    memset(&S,0,sizeof S); for(i=0;i<ND;i++) d->Q[i][i]=1; for(i=0;i<ND;i++) d->r[i]=I(0); for(i=0;i<NZ;i++) d->r0[i]=I(0);
    for(i=0;i<nu;i++) d->r0[1+i]=pm(bx[i]);
    S.Pp[0][0]=L->ec; S.Pp[0][1]=L->h; S.Y[2][0]=1; S.Y[4][0]=1-Zc[4][0]; S.Y[8][0]=1+Zc[4][0];
    for(k=0;k<=D;k++){ for(i=0;i<3;i++) S.Pp[1+i][k]=Zc[i][k]; if(k){ S.Y[4][k]=-Zc[4][k]; S.Y[8][k]=Zc[4][k]; } S.Y[5][k]=Zc[3][k]; S.Y[9][k]=-Zc[3][k]; }
    for(i=0;i<nu;i++){ int q=zix(L,i); for(j=0;j<nu;j++){ double v=V[i][j]; if(q<3) d->Cp[1+q][1+j]=v; else if(q==3){ d->C[5][1+j]=v; d->C[9][1+j]=-v; } else if(q==4){ d->C[4][1+j]=-v; d->C[8][1+j]=v; } } }
    for(x=0;;x+=h){ h=x==0?(fine_origin?0.25:0.5):next_h(x);
      for(k=0;k<L->nb;k++) if(x==L->Xk[k]){ double C2[ND][NZ],Y2[ND][D+1];
        for(i=0;i<nc;i++){ int ro=base+nc*k+i; for(j=0;j<ND;j++) w[j]=I(j==i); row_eval(d,w,&c0,cj,&er); c0=prng(psub(pdbl(S.Y[i]),pdbl(Zc[5+12*k+i])));
          for(j=0;j<nu;j++) cj[1+j]=sub(cj[1+j],I(V[ro][j]));
          need[ro]=rowneed(c0,cj,er,d,ro,nu); if(verbose>1){ double g=0,vm=0; int gj=0,vj=0; for(j=1;j<=nu;j++){ double q=mag(mul(j==1+ro?sub(cj[j],I(1)):cj[j],d->r0[j])); if(q>g){g=q;gj=j-1;} if(dabs(V[ro][j-1])>vm){vm=dabs(V[ro][j-1]);vj=j-1;} } fprintf(stderr,"  b%d.%d need %.1e c0 %.1e er %.1e lin %.1e(%d) V %.1e(%d)\n",k,i,need[ro],mag(c0),mag(er),g,gj,vm,vj); } }
        memset(C2,0,sizeof C2); for(i=0;i<ND;i++){ int q=i<nc?i:i-4; double sg=(i>=nc&&(i&1))?-1:1; for(j=0;j<=D;j++) Y2[i][j]=sg*Zc[5+12*k+q][j]; for(j=0;j<nu;j++) C2[i][1+j]=sg*V[base+nc*k+q][j]; }
        memcpy(S.Y,Y2,sizeof Y2); memcpy(d->C,C2,sizeof C2); for(i=0;i<ND;i++){ d->r[i]=I(0); for(j=0;j<ND;j++) d->Q[i][j]=i==j; } }
      if(x==L->X) break;
      if(!ps_step(&S,x,h,x==0,0)) return 0;
      { int has0=!(fr_rng.n<0)&&!(fr_rng.h<0),gdef=(gr_rng.n<0)||(gr_rng.h<0),sgg=gr_rng.h<0?-1:1;
        if(has0){ if(!gdef) bad=2; if(zstate==0){ nodes++; zstate=sgg; zl=x; } else if(zstate!=sgg) bad=2; zh=x+h; } else zstate=0; } }
    /* ---- end point: background cone ---- */
    set_hull(d,dv,dp4); iv X_=I(x),iX=inv(X_); ps par[6],e,a,A,C,m0,j0; for(i=0;i<4;i++) par[i]=pdev(S.Pp[i],dp4[i]); e=par[0];
    ps y1=pdev(S.Y[1],dv[1]),one=pcon(I(1)); a=psc(pdev(S.Y[0],dv[0]),X_); A=padd(one,pmul(e,a)); C=psub(one,pmul(e,y1));
    m0=psc(pmul(a,pinv(A)),I(0.5*x)); j0=pmul(padd(a,y1),pinv(C)); iv pb[4]; for(i=0;i<4;i++) pb[i]=prng(par[i]); iv mr=prng(m0),jr=prng(j0);
    ps rf=horner(PTf.cr,PTf.Tm,iX,0),F0=psub(pdbl(S.Y[3]),pmul(rf,pdbl(S.Y[2]))); for(i=0;i<ND;i++) w[i]=I(0); w[3]=I(1); w[2]=neg(prng(rf));
    iv cz; row_eval(d,w,&cz,cj,&er); double c=mid(cj[1])!=0?d->C[2][1]/mid(cj[1]):0; iv wl[ND],lj[NZ],le,l; for(i=0;i<ND;i++) wl[i]=neg(mul(I(c),w[i])); wl[2]=add(wl[2],I(1));
    row_eval(d,wl,&cz,lj,&le); l=add(prng(psub(pdbl(S.Y[2]),psc(F0,I(c)))),le); for(j=1;j<=nu;j++) l=add(l,mul(lj[j],d->r0[j]));
    int fsgn=l.h<0?-1:1,it,ok=0; if(fsgn<0) l=neg(l); if(!(lo(l)>0)){ fail("f slice"); return 0; }
    double df=1e-7,ac=dabs(c),fcap=0,nuf=0,kapf=0; bgb bb; par[4]=m0; par[5]=j0; tb tf=ptail_bounds(&PTf,par);
    for(it=0;it<40&&!ok;it++){ iv den=sub(I(1),mul(I(ac),I(df))); if(!(lo(den)>0.2)){ fail("f cone"); return 0; } fcap=l.h/lo(den);
      nuf=-(df-tf.nu); kapf=tf.rm+df; if(!(nuf*x>1.0)){ fail("nu f"); return 0; }
      if(!bg_bounds(x,fcap,kapf,nuf,pb[0],pb[1],mr,jr,&bb)) return 0;
      par[4]=widen(m0,bb.Dm); par[5]=widen(j0,bb.Dj); tf=ptail_bounds(&PTf,par);
      double ex=pb[0].h*x*bb.Am*fcap*fcap,rhs=tf.R+df*df+ex*(tf.rm+df),nu2=-(df-tf.nu); int same=!(nu2<nuf)&&!(tf.rm+df>kapf);
      if(tf.gap>0&&same&&rhs<-((-tf.gap)*df)) ok=1; else if(!(rhs<-((-tf.gap)*df))) df=1.2*rhs/tf.gap+1e-13; }
    if(!ok){ fail("f cone inequality"); return 0; }
    iv f2=add(prng(pdbl(S.Y[2])),dv[2]); need[0]=rowneed(prng(F0),cj,er,d,0,nu)+df*mag(f2); if(!(need[0]<bx[0])) bad=bad?bad:1;
    if(verbose) fprintf(stderr,"  att %d df %.1e fcap %.2e R %.1e gap %.3f need0 %.2e box %.2e nodes %d bad %d\n",att,df,fcap,tf.R,tf.gap,need[0],bx[0],nodes,bad);
    /* ---- modes ---- */
    tb tp=ptail_bounds(&PTp,par),tm=ptail_bounds(&PTm,par); iv is2=inv(add(sqr(pb[2]),sqr(pb[3]))); double Sm=cm2(pb[2],pb[3]),iSm=usqrt(is2.h),w2=mag(add(I(1),mul(pb[0],pb[1]))),e_=pb[0].h,F=fcap,Am=bb.Am,Cm=bb.Cm,km=bb.km,u[2];
    for(k=0;k<2;k++) u[k]=cm2(add(prng(pdbl(S.Y[4+4*k])),dv[4+4*k]),add(prng(pdbl(S.Y[5+4*k])),dv[5+4*k]));
    double K=L->real?1:dmax(1,u[0]/u[1]),Nw=dmax(u[1],u[0]/K),dp=1e-6,dn=1e-6; ok=0; if(!(K<1e12)){ fail("weight"); return 0; }
    for(it=0;it<60&&!ok;it++){ double a_=0.5*(K+1),pp=(tp.rm+dp)*K,pn=tm.rm+dn,p=0.5*(pp+pn),g=kapf*F;
      double Lx=2*(e_*g*a_+w2*iSm*(g*a_+F*p)),Lm=x*Lx,T1=x*Am*F*F;
      double np=Am*Lx+e_*(e_*km*T1*Lm+2*x*Am*F*(km*a_+Cm*Sm*a_)+2*x*g*p),nml=2*Am*Lx+2*e_*T1*Lm+4*x*Am*F*a_,h2=0.5*w2*iSm,Eu=h2*F*np;
      double Ep=e_*F*Am*km*Lm+0.5*e_*nml*g+0.5*e_*Sm*F*Am*Cm*Lm+h2*g*np,Edp=(Ep+e_*T1*pp+tp.rm*Eu)*(1/K),Edn=Ep+e_*T1*pn+tm.rm*Eu;
      double mup=-(dp+Eu/K-tp.nu),mun=-(dn+Eu-tm.nu),mu=-dmax(-mup,-mun),gp=-(tp.Px-tp.nu-mu),gn=-(dn+Eu-tm.gap); if(!(gp>0)||!(gn>0)||!(mu>0)) break;
      double rp=tp.R+Edp,rn=tm.R+Edn; int okp=rp<-((-gp)*dp),okn=rn<-((-gn)*dn); if(okp&&okn&&(L->real||tm.nx<mup)) ok=1;
      if(!okp) dp=1.1*rp/gp+1e-14;
      if(!okn) dn=1.1*rn/gn+1e-14; }
    if(L->real&&ok) dp=dn=dmax(dp,dn);
    if(verbose) fprintf(stderr,"  modes ok %d dp %.1e dn %.1e Rp %.1e Rn %.1e nu %.3f %.3f gap %.3f K %.1e u- %.2e S %.6f %.6f %.6f %.6f\n",ok,dp,dn,tp.R,tm.R,tp.nu,tm.nu,tm.gap,K,Nw,lo(pb[2]),pb[2].h,lo(pb[3]),pb[3].h);
    if(!ok){ fail("mode cone inequality"); return 0; }
    for(i=1;i<base;i++){ int uu=i<=2?4:8; ptail*T_=i<=2?&PTp:&PTm; ps rr=horner(T_->cr,T_->Tm,iX,0),ri=horner(T_->ci_,T_->Tm,iX,0),q; for(j=0;j<ND;j++) w[j]=I(0);
      if(i&1){ w[uu+2]=I(1); w[uu]=neg(prng(rr)); w[uu+1]=prng(ri); q=padd(psub(pdbl(S.Y[uu+2]),pmul(rr,pdbl(S.Y[uu]))),pmul(ri,pdbl(S.Y[uu+1]))); }
      else { w[uu+3]=I(1); w[uu+1]=neg(prng(rr)); w[uu]=neg(prng(ri)); q=psub(psub(pdbl(S.Y[uu+3]),pmul(rr,pdbl(S.Y[uu+1]))),pmul(ri,pdbl(S.Y[uu]))); }
      row_eval(d,w,&cz,cj,&er); need[i]=rowneed(prng(q),cj,er,d,i,nu)+(i<=2?dp*K*Nw:dn*Nw);
      if(verbose) fprintf(stderr,"   r%d c0 %.1e er %.1e cone %.1e need %.1e box %.1e\n",i,mag(prng(q)),mag(er),i<=2?dp*K*Nw:dn*Nw,need[i],bx[i]); }
    for(i=1;i<nu;i++) if(!(need[i]<bx[i])) bad=bad?bad:1;
    if(verbose){ for(k=0;k<L->nb;k++){ double q=0,b=0; for(i=0;i<nc;i++){ q=dmax(q,need[base+nc*k+i]); b=dmax(b,bx[base+nc*k+i]); } fprintf(stderr,"   b%d %.1e/%.1e",k,q,b); } fprintf(stderr,"\n"); }
    if(!bad&&zstate!=0) bad=2;
    if(!bad&&!(nodes==1&&fsgn<0)){ fail("node count"); return 0; }
    if(!bad){ if(get_mxcsr()&MX_BAD){ fail("fp exception"); return 0; } if(!(lo(pb[2])>0)){ fail("Re S sign"); return 0; } if(!L->real && !(lo(pb[3])>0)){ fail("Im S sign"); return 0; }
      R_->eps=pb[0];R_->G=pb[1];R_->SR=pb[2];R_->SI=pb[3]; int qr=L->real?2:3; R_->bR=prng(pdbl(Zc[3])); R_->bI=L->real?I(0):prng(pdbl(Zc[4]));
      for(j=0;j<nu;j++){ R_->bR=add(R_->bR,mul(I(V[qr][j]),pm(bx[j]))); if(!L->real) R_->bI=add(R_->bI,mul(I(V[4][j]),pm(bx[j]))); }
      R_->m=prng(par[4]);R_->j=prng(par[5]);R_->df=df;R_->d=dn;R_->nodes=nodes;R_->zero_lo=zl;R_->zero_hi=zh;R_->fX=fcap;R_->gapu=tm.gap; return 1; }
    for(i=0;i<nu;i++) bx[i]=need[i]*(att==0?1.8:(att<3?1.4:1.7))+1e-300;
    for(i=1;i+1<nu;i+=2){ double q=dmax(bx[i],bx[i+1]); bx[i]=dmax(bx[i],0.3*q); bx[i+1]=dmax(bx[i+1],0.3*q); } }
  fail("no inclusion"); return 0; }
static double rdhex(FILE*f,int*ok){ char b[64]; if(fscanf(f,"%63s",b)!=1){ *ok=0; return 0; } return strtod(b,0); }
/* usage: ebs_cert leaves.txt first last [v]   lines: id real ec h Xb X nb X1..Xnb G SR SI bR bI */

static int run_selftest(void){
  int pass = 0, total = 6;
  leaf L; res R;
  double base_xk[6] = {2.5, 5.0, 7.5, 10.0, 12.0, 14.0};
  int i;
  printf("SELFTEST: running %d negative-control (sabotage) checks\n", total);

  /* S1: Wrong sign of Re(S) (stable/decaying half-plane Re(S) < 0 must be rejected) */
  memset(&L, 0, sizeof L); L.real=0; L.ec=0.1; L.h=0x1p-14; L.Xb=16; L.X=16; L.nb=6;
  for(i=0;i<6;i++) L.Xk[i]=base_xk[i];
  L.z[0]=2.069356; L.z[1]=-0.098319; L.z[2]=0.501995; L.z[3]=0.5838; L.z[4]=1.6104;
  set_mxcsr(MX_UP); fail_flag=0;
  if(!certify(&L,&R)){ pass++; printf("  [PASS] S1 rejected negative Re(S): %s\n", fail_msg); }
  else printf("  [FAIL] S1 accepted negative Re(S)!\n");

  /* S2: Wrong node count (genuine n=2 two-node excited star with complex unstable quartet at eps=0.05) */
  { double xk2[6] = {2.0, 5.0, 8.5, 12.0, 15.5, 19.0};
    memset(&L, 0, sizeof L); L.real=0; L.ec=0.05; L.h=0x1p-20; L.Xb=22; L.X=22; L.nb=6;
    for(i=0;i<6;i++) L.Xk[i]=xk2[i];
    L.z[0]=2.1027171615; L.z[1]=0.06165552; L.z[2]=0.24994366; L.z[3]=0.33123032; L.z[4]=3.76905833;
    set_mxcsr(MX_UP); fail_flag=0;
    if(!certify(&L,&R)){ pass++; printf("  [PASS] S2 rejected n=2 two-node star: %s\n", fail_msg); }
    else printf("  [FAIL] S2 accepted n=2 two-node star!\n"); }

  /* S3: Purely imaginary (oscillatory) bound mode Re(S) = 0 of n=1 near eps=0 must be rejected */
  { double xk3[6] = {3.0, 6.0, 9.0, 12.0, 15.5, 19.0};
    memset(&L, 0, sizeof L); L.real=0; L.ec=0x1p-17; L.h=0x1p-18; L.Xb=22; L.X=22; L.nb=6;
    for(i=0;i<6;i++) L.Xk[i]=xk3[i];
    L.z[0]=1.71114043; L.z[1]=0.0; L.z[2]=0.33890911; L.z[3]=0.0; L.z[4]=-11.68377602;
    set_mxcsr(MX_UP); fail_flag=0;
    if(!certify(&L,&R)){ pass++; printf("  [PASS] S3 rejected oscillatory Re(S)=0 mode: %s\n", fail_msg); }
    else printf("  [FAIL] S3 accepted Re(S)=0 mode!\n"); }

  /* S4: Negative Im(S) for complex leaf must be rejected */
  memset(&L, 0, sizeof L); L.real=0; L.ec=0.1; L.h=0x1p-14; L.Xb=16; L.X=16; L.nb=6;
  for(i=0;i<6;i++) L.Xk[i]=base_xk[i];
  L.z[0]=2.069356; L.z[1]=0.098319; L.z[2]=-0.501995; L.z[3]=0.5838; L.z[4]=-1.6104;
  set_mxcsr(MX_UP); fail_flag=0;
  if(!certify(&L,&R)){ pass++; printf("  [PASS] S4 rejected negative Im(S): %s\n", fail_msg); }
  else printf("  [FAIL] S4 accepted negative Im(S)!\n");

  /* S5: Over-wide leaf h = 0.004 must be rejected by mode cone inequality */
  memset(&L, 0, sizeof L); L.real=0; L.ec=0.1; L.h=0.004; L.Xb=16; L.X=16; L.nb=6;
  for(i=0;i<6;i++) L.Xk[i]=base_xk[i];
  L.z[0]=2.069356; L.z[1]=0.098319; L.z[2]=0.501995; L.z[3]=0.5838; L.z[4]=1.6104;
  set_mxcsr(MX_UP); fail_flag=0;
  if(!certify(&L,&R)){ pass++; printf("  [PASS] S5 rejected over-wide leaf h=0.004: %s\n", fail_msg); }
  else printf("  [FAIL] S5 accepted over-wide leaf!\n");

  /* S6: Division by zero interval check must fail cleanly */
  set_mxcsr(MX_UP); fail_flag=0;
  (void)inv(I2(-1.0, 1.0));
  if(fail_flag){ pass++; printf("  [PASS] S6 rejected zero-straddling interval division: %s\n", fail_msg); }
  else printf("  [FAIL] S6 accepted zero-straddling division!\n");

  set_mxcsr(0x1F80u);
  printf("SELFTEST SUMMARY: %d/%d sabotage checks rejected\n", pass, total);
  return pass == total ? 0 : 1;
}

int main(int argc,char**argv){
  if(argc>=2 && strcmp(argv[1],"--selftest")==0){ set_mxcsr(MX_UP); build(); return run_selftest(); }
  if(argc<4) return 2;
  FILE*f=fopen(argv[1],"r"); if(!f) return 2;
  int a=atoi(argv[2]),b=atoi(argv[3]),id,real,nfail=0; verbose=argc>4?argc-4:0;
  set_mxcsr(MX_UP); build();
  while(fscanf(f,"%d %d",&id,&real)==2){ leaf L; int ok=1,i; memset(&L,0,sizeof L); L.real=real;
    set_mxcsr(0x1F80u);
    L.ec=rdhex(f,&ok);L.h=rdhex(f,&ok);L.Xb=rdhex(f,&ok);L.X=rdhex(f,&ok); L.nb=(int)rdhex(f,&ok); if(L.nb<0||L.nb>NBM) return 2; for(i=0;i<L.nb;i++) L.Xk[i]=rdhex(f,&ok); for(i=0;i<5;i++) L.z[i]=rdhex(f,&ok);
    if(!ok) return 2;
    if(id<a||id>b) continue;
    set_mxcsr(MX_UP); res R; fail_flag=0; if(verbose) fprintf(stderr,"leaf %d\n",id);
    int good=certify(&L,&R)&&!fail_flag&&!(get_mxcsr()&MX_BAD);
    set_mxcsr(0x1F80u);
    if(!good){ nfail++; printf("%d FAIL %s\n",id,fail_msg); fflush(stdout); continue; }
    #define PI(x) printf(" %a %a",lo(x),(x).h)
    printf("%d OK %d",id,real); PI(R.eps);PI(R.G);PI(R.SR);PI(R.SI);PI(R.bR);PI(R.bI);PI(R.m);PI(R.j);
    printf(" %d %a %a %a %a %a\n",R.nodes,R.zero_lo,R.zero_hi,R.df,R.d,R.fX); fflush(stdout);
  }
  return nfail?1:0; }
